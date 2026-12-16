# CRPS QSP 모델 검증 보고서 · Validation Report

**Model:** `complex-regional-pain-syndrome/` (Complex Regional Pain Syndrome, CRPS)
**Date (UTC):** 2026-12-16
**Validated by:** Claude Code · `claude-opus-5-5` (session configured for Claude Opus 5.5)
**Verdict:** **FAIL → PASS** (v1 repaired in place as v1.1; 34 → 35 ODEs)

---

## 0. Summary · 요약

v1 was, mechanically, the most solid model this validation series has met so far.
It compiled on the first attempt, ran every scenario, held its healthy control at
an **exact** fixed point (zero drift over three years), and agreed with its own
independent Python transcription to **0.01 at every state and every timepoint**.
Every single quantitative claim in its header reproduced exactly.

It still failed validation, for reasons that had nothing to do with its machinery
and everything to do with what it actually said:

1. **It was a three-valued model reported as a quantitative one.** Across all six
   analyses, 109 of the reported endpoint values were one of exactly three
   numbers — `0.00`, `5.50`, `6.92`. Prednisolone started at day 7 and ketamine
   started at day 30 produced *byte-identical* 3-year states.
2. **Nothing ever recovered on its own, and one arm cured everyone.** No untreated
   patient improved at any trait value; rehabilitation resolved 100% of patients
   it reached, to `NRS 0.000 / ROM 1.000 / BMD 1.000` exactly.
3. **It could not produce a rate**, so the two epidemiological anchors it cited
   (~7% CRPS after distal radius fracture; the Bean 2014 outcome distribution)
   had never been tested against it.
4. **Its own diagnostic flag was miscalibrated** so that only the most severe tier
   ever counted as having CRPS.
5. **The Shiny app could never load its model** — one wrong argument position.
6. **Not one of its 69 references had a PMID.** All were PubMed *search-query*
   URLs, with a note at the top of the file justifying the practice.

All six are fixed. The model now reproduces both epidemiological anchors it had
only ever cited, and every anchor v1 *did* reproduce still reproduces.

---

## 1. Code · 코드

| Check | v1 | v1.1 |
|---|---|---|
| `mread()` compiles | ✅ first attempt | ✅ |
| 3-year run, no NA | ✅ 1096 rows | ✅ |
| Healthy control (`INJ_AMP=0`) is an exact fixed point | ✅ drift 0 | ✅ drift 0 |
| Agreement with the Python transcription | ✅ ≤0.01 everywhere | ✅ (v1 path preserved) |
| Shiny app loads the model | ❌ **never** | ✅ |
| Shiny renders in a C/POSIX locale | ❌ 64 mojibake tokens/tab | ✅ 0 |

### 1.1 The Shiny app could never load its model

```r
MODEL_FILE <- "crps_mrgsolve_model.R"
mod <- mrgsolve::mread_cache("crps", MODEL_FILE)     # v1
```

`mread_cache(model, project, ...)` — v1 passed the **model file where the project
directory belongs**, so mrgsolve looked for `crps.cpp` inside a directory named
`crps_mrgsolve_model.R`. Reproduced verbatim:

```
Error: the model file crps.cpp does not exist.
```

The app had therefore never been run. Fixed to `mread_cache(MODEL_FILE, soloc = ...)`.

### 1.2 Korean labels rendered as mojibake in any default container

The same class of defect found in the CVID model. Every non-ASCII control label,
plot title and facet name was a literal UTF-8 string in the source. R parses a
source file in the session's native encoding, so in the C/POSIX locale that most
containers default to, those strings are stored **unflagged** and Shiny escapes
them to `<U+D1B5><U+C99D>` in the browser. Measured in headless Chromium before
the fix: **64 mojibake tokens on every one of the 8 tabs**.

Note that a `Sys.setlocale()` call at the top of the app *cannot* fix this — R
parses the entire file before executing any of it, so the literals are already
stored by the time the call runs. The fix is to escape them: 575 non-ASCII
characters inside string literals were rewritten as `\uXXXX`, which parses to a
correctly flagged UTF-8 string in **any** locale. A further 106 characters sat
inside **backticked Korean identifiers** (`select(day, \`통증 NRS\` = PAIN, ...)`),
which cannot take `\u` escapes; those three `select()` blocks were rewritten to
select by column name and apply escaped labels afterwards with `names<-`.

---

## 2. The scientific problem with v1: a three-valued model

This is the finding that drove the verdict. Below is v1's own arm-decomposition
table (3-year NRS), unedited:

```
     prednisolone  NAC rehabilitation pred_plus_nac full_package
d7           5.50 5.50           0.00          5.50         0.00
d30          5.50 5.50           0.00          5.50         0.00
d60          6.92 6.92           0.00          6.92         0.00
d120         6.92 6.92           6.92          6.92         6.92
d240         6.92 6.92           6.92          6.92         6.92
```

Twenty-five cells, three distinct values. The dose-vs-timing table is 25 cells
with two values. The insult scan returns `5.50` for every injury magnitude from
0.10 to 0.90 — a nine-fold range of insult producing a bit-identical outcome.
Counting every endpoint reported by all six analyses: **50 × `6.92`, 40 × `0.00`,
19 × `5.50`.**

Three consequences, each of which contradicts the literature the model cites as
its own anchors:

- **No spontaneous resolution exists anywhere in the model.** Bean 2014 (cited in
  the header) is a systematic review showing that most CRPS patients improve
  substantially over the first year. v1 had no trajectory that did this.
- **Rehabilitation was a deterministic, universal cure** (`NRS` exactly `0.000`).
  Moseley 2004/2006 and Barnhoorn 2015, also cited in the header, report partial
  mean improvements and one essentially null result on pain.
- **The therapeutic window was a razor edge**: complete resolution if the package
  started on day 90, nothing whatsoever on day 95.

---

## 3. The CSS surrogate excluded all but the most severe patients

v1 scored each of the four Harden domains as a **linear fraction of its maximum**:

```c
double css_pain  = 4.0 * (PAIN / PAIN_MAX);
double css_motor = 4.0 * ((ROM_MAX - ROM) / ROM_MAX);
double ACTIVE_CRPS = (CSS >= 5.0 && PAIN >= 3.0) ? 1.0 : 0.0;
```

A patient sitting at NRS 4.7 with ROM 0.6 and a cool limb scores **3.9** and is
classified as **not having CRPS**. In practice only the glial-latched tier ever
crossed `CSS >= 5`, which is why — when a population was first built on v1's
structure — *100% of the patients who met the model's CRPS definition were also
latched.* The model could not represent a CRPS patient who recovers, because it
could not classify one as a CRPS patient in the first place.

The real CSS counts **signs and symptoms present**. Each domain is now saturating
with a half-maximal point at a clinically evident rather than extreme level, and
the diagnostic flag implements the **Budapest breadth rule** — signs in ≥3 of the
4 domains — which is what actually separates CRPS from ordinary post-fracture
pain and stiffness, and which no total-score cut-off can express.

---

## 4. v1.1 changes

Each is revertible to v1 behaviour by zeroing a single parameter, which is how
they were checked.

| # | Change | Revert by |
|---|---|---|
| 1 | **Fear extinction** (`KEXT`, `EXT_FLOOR`): the fear-avoidance gain decays with non-catastrophic re-exposure, making the course a *race* between the glial latch closing and the behavioural ring losing its drive | `KEXT = 0` |
| 2 | **Structural ratchet** (`STRUCT`, 35th ODE): small-fibre loss (IENFD −29%, Oaklander 2006 — cited by v1 but represented nowhere in it) and capsular contracture, accruing over months, remodelling over years | `KIN_STRUCT = 0` |
| 3 | **Virtual population** (`$OMEGA`, **default all-zero**) over the traits the model already had: `KFEAR`, `KEXT`, `SYMP_TONE`, `INJ_AMP`, adherence | default |
| 4 | **CSS recalibration + Budapest breadth rule** | — |

Because `$OMEGA` defaults to zero, every deterministic analysis still runs
deterministically; a population is created explicitly with `omat()` at call time.

Three new analysis functions: `CRPS_vpop_incidence()`, `CRPS_vpop_arms()`,
`CRPS_vpop_window()`.

---

## 5. Calibration

### 5.1 Anchors v1 reproduced — all still reproduce in v1.1

| Anchor | Target | v1 | v1.1 |
|---|---|---|---|
| Sigtermans 2009 ketamine 100-h infusion | NRS 7.2 → 2.7 during infusion; benefit gone by ~11 wk | 6.04 → 3.01 (d34); back within 0.12 by d44 | 6.03 → **3.00** (d34); within 0.12 by d44 |
| Ketamine Cmax | — | 258 ng/mL | **258** ng/mL |
| Varenna 2013/2017 neridronate | VAS benefit persisting to 1 y; CTX-I suppressed; BMD preserved | CTX-I −61%, BMD 0.994 vs 0.867 | CTX-I **−65%**, BMD **0.995 vs 0.896**, ΔNRS **−2.34** at 1 y |
| Kemler 2000 → 2008 SCS | large benefit at 6 mo, lost by 5 y | +3.27 (mo 7) → +0.15 (mo 60) | **+3.25** → **+0.15** |
| Goebel 2017 LIPS (IVIG negative) | null late | null | null |

### 5.2 Anchors v1 cited but never tested — now reproduced

| Anchor | Target | v1 | v1.1 |
|---|---|---|---|
| Beerthuizen 2012: CRPS after distal radius fracture | ~7% | **not computable** | **6.6%** at 3 months (n = 800) |
| Bean 2014: outcome of CRPS at 1 year | majority improve, persistent minority | **not computable** | **75% improved / 25% latched** |

Virtual fracture population, n = 800:

```
  day pct_active_CRPS pct_latched pct_NRS_ge3 median_NRS p90_NRS median_ROM
   90             6.6         ...         ...        ...     ...        ...
 1095             1.6         1.6         1.6       0.79    0.97      0.918
CRPS at 3 months: 6.6%   (anchor ~7%, Beerthuizen 2012)
Of those cases at 1 year: resolved(NRS<2) 75%, severe(>=5) 25%, latched 25%
```

### 5.3 Where the incidence actually comes from — an unexpected result

Incidence turned out to be governed not by the fear trait but by the spread of
**sympathetic/vasomotor responsiveness**, because the **vasomotor domain is the
one that decides the diagnosis**: the median fracture patient sits at exactly two
involved domains (pain, motor) and it is the temperature asymmetry that supplies
the third. The calibrated `ESYMP` variance is correspondingly tiny (0.004); with
`ESYMP` at 0.12 the model latches 21.5% of a population.

---

## 6. A finding about v1's headline claim

v1's first and most prominent assertion was:

> "the fear-avoidance gain KFEAR, a *psychological* parameter, is the switch …
> A psychological gain, not a nociceptive one, decides both whether the disease
> persists and which of the two chronic states it settles into."

**This is an artifact of varying one parameter at a time.** Holding every other
trait at its typical value and sweeping `KFEAR` does produce the bifurcation. But
when the traits are varied *together*, as they are in any real population, the
latch is reached by a **purely autonomic route**: with only sympathetic tone
varying (ω² = 0.12) and the fear gain pinned low at `KFEAR = 0.22`, **21.5% of
patients latch**; with only insult magnitude varying, 15.0% do.

Isolating each η individually (n = 200 each, 3-year endpoint):

| η varied alone | % latched at 3 y |
|---|---|
| `EKFEAR` | 0.0 |
| `EKEXT` | 0.0 |
| `ESYMP` | **21.5** |
| `EINJ` | **15.0** |
| `EREHAB` | 0.0 |

The claim is not false, but it is far weaker than stated: it holds only on a
one-dimensional slice through parameter space. This is recorded here rather than
removed from the model, because the KFEAR bifurcation is real and is now the
mechanism that generates the 7% incidence.

---

## 7. v1.1 behaviour

### 7.1 The trait scan is now a graded recovery, not a second chronic tier

```
   KFEAR  NRS  CSS   ROM   GLIA LATCHED REMISSION
    0.20 0.88 2.15 0.909  0.055       0         1
    0.50 1.47 3.20 0.843  0.093       0         1
    0.70 2.24 4.25 0.756  0.139       0         1
    0.75 2.51 4.55 0.726  0.153       0         1
    0.80 6.62 8.35 0.373  0.586       1         0
    1.00 6.70 8.39 0.350  0.586       1         0
```

One bifurcation (0.75 → 0.80), with everything below it ending in remission with
**residual** pain and stiffness rather than at a perfect cure.

### 7.2 The window is graded below the cliff

Deterministic package start day → 3-year NRS:
`d3 0.20 · d7 0.23 · d14 0.32 · d21 0.43 · d30 0.58 · d45 0.80 · d60 1.00 ·
d75 1.21 · d90 6.70`. In v1 every one of d3–d90 was exactly `0.00`.

In the **population** (`CRPS_vpop_window()`, n = 600 fracture patients, 90
enrolled on the untreated counterfactual) the cliff becomes a curve:

```
 start_day  n NRS_3y pct_remission pct_latched
         7 90   0.30         100.0         0.0
        30 90   0.53         100.0         0.0
        60 90   1.35          88.9        11.1
        90 90   2.17          75.6        24.4
       120 90   2.34          73.3        26.7
       180 90   2.37          73.3        26.7
       365 90   2.38          73.3        26.7
```

This is the shape an early-treatment trial would actually measure — a steady
erosion of benefit that is already two-thirds spent by day 90 and complete by
day 120 — rather than v1's step from 100% cure at day 90 to nothing at day 95.

### 7.3 A sharper negative result on anti-inflammatory arms

In v1, prednisolone bought a tier downgrade (5.50 vs 6.92) if given within ~30
days. In v1.1 prednisolone alone gives **6.70 at every start day** — no benefit
at all. With fear extinction present, the patients a steroid could have rescued
now rescue themselves, and the ones it cannot rescue are already latched. The
anti-inflammatory arm is invisible in *both* directions. This is a stronger, not
weaker, statement about why those trials read out null.

### 7.4 Ketamine: the failed supra-additivity hypothesis, sharpened

700-day effects: ketamine **+0.00**, rehabilitation **+6.18**, both **+6.19**,
interaction **+0.01**. Ketamine reproduces Sigtermans exactly in the short term
and contributes nothing at all to where the patient ends up.

---

## 8. Recorded misses and open items

1. **Treatment arms at day 90 barely separate** (untreated 73.3% remission at 1 y
   vs 75.6% for the full package, n = 90 enrolled of 1500). This is the model's
   own claim — that by the time Budapest criteria are confidently met the window
   has shut — and it is a real, debated, falsifiable statement that would explain
   much of the null CRPS trial literature. It is recorded rather than tuned away,
   but it does mean the arm comparison at realistic enrolment times is
   uninformative by construction.
2. **Enrolment before ~day 60 is not meaningful.** At day 30 after a fracture
   essentially every limb is painful, swollen and warm, so the breadth rule flags
   all of them. This mirrors why CRPS is not diagnosed at one month clinically,
   but it means `CRPS_vpop_arms()` must enrol at day 90 and therefore sits past
   the window.
3. **The CSS surrogate remains a 4-domain, 0–16 construct**, not the 17-item
   Harden instrument; the sudomotor and trophic domains are absent.
4. **`EXT_FLOOR = 0.40` and `KEXT`'s half-life (~190 d) are assumptions**, not
   fitted to a fear-extinction dataset. They were chosen so that the latched
   default patient stays latched while the sub-threshold branch recovers; no
   direct measurement anchors them.
5. **`ST_MAX = 0.50` is an assumption.** The −29% IENFD figure (Oaklander 2006)
   anchors the existence and rough scale of the structural term, not its ceiling.
6. **The deterministic window still has a cliff** between day 75 and day 90. Only
   the population smooths it.

---

## 9. Map · 기계론적 지도

| | v1 | v1.1 |
|---|---|---|
| Nodes | 181 | **184** |
| Clusters | 20 | **21** |
| Edges | 263 | **282** |
| Inhibitory (`arrowhead=tee`) | 32 | **34** |

A `cluster_v11` subgraph was added for fear extinction, the structural ratchet,
the trait distribution, the Budapest breadth rule and the two population
read-outs, wired into the existing peripheral, autonomic, cortical and endpoint
clusters. Several of the new edges close genuine feedback loops across clusters,
which broke Graphviz's ranking (`trouble in init_rank`); those edges carry
`constraint=false`. Re-rendered to SVG and 150 dpi PNG.

---

## 10. References · 참고문헌

v1 had **69 citations and zero PMIDs** — every link was a PubMed `?term=` search
query, with a note at the top of the file presenting this as a deliberate choice.
It is not acceptable under this library's validation standard, which requires
every PMID to be fetched and its title compared against the citation.

| | v1 | v1.1 |
|---|---|---|
| Entries | 70 (69 citations + 1 software/URL) | **73** |
| With verified PMID | **0** | **73 / 73** |

- **VERIFIED 61 · CORRECTED 8 · UNFINDABLE 1** (+1 software entry replaced), then
  4 new references added.
- **Two entries were placeholders, not citations, and were removed:**
  - *"Ribba B, et al. Model-informed drug development / QSP for pain indications
    (review)"* — no journal, no year, no such PubMed record by anyone. Replaced
    by Goulooze et al., *Eur J Pharm Sci* 2017, PMID 28506867.
  - *"Baral R, et al. / mrgsolve 문서"* — not PubMed-indexed, and the author name
    was wrong (mrgsolve is Baron KT's). Replaced by Elmokadem, Riggs & Baron,
    *CPT Pharmacometrics Syst Pharmacol* 2019, PMID 31652028.
- **Eight corrected**, including four that were not citations at all but
  author + journal-range placeholders (e.g. *"Birklein F, et al. … Neurology /
  Neurosci Lett. 2001-2011 계열"*), one paraphrased title that does not exist
  (Harden 2017 CSS), and one **wrong journal** (Varenna 2017 is *Pain Med*, not
  *Rheumatology*).

`python3 scripts/validate_refs.py complex-regional-pain-syndrome/crps_references.md`
→ **73/73 references verified; 0 need attention.**

---

## 11. Shiny · 대시보드

| Check | Result |
|---|---|
| App loads its model | ✅ (was broken) |
| `testServer` outputs | **14 / 14** render, launched in `LC_ALL=C` |
| Tabs in headless Chromium | 8 / 8 |
| Console / page errors | **0** |
| Mojibake tokens per tab | 64 → **0** |

---

## 12. Verdict

**FAIL → PASS.**

v1 was mechanically excellent and scientifically inadmissible: a deterministic,
three-valued model whose single most consequential output (rehabilitation cures
100% of patients up to day 90, and nobody ever recovers without it) contradicted
the trials listed in its own calibration-anchor block, and whose references
carried no PMIDs at all.

v1.1 keeps everything v1 got right — the three-attractor topology, the glial
latch, the timing-beats-dose result, and every calibration anchor it reproduced —
and adds the two things it was missing: a mechanism for spontaneous recovery, and
a population. With those, the model reproduces the two epidemiological anchors it
had only ever cited, and it now reports rates with spread instead of three
repeating numbers.
