# Dengue / Severe Dengue QSP model — validation report

**Date (UTC):** 2026-12-17
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Directory:** `dengue/`
**Verdict:** PARTIAL → PASS (v1.1 repair in place, no rebuild)

---

## 1. Summary

This is the first model in the queue whose author left behind an independent
re-implementation, and that re-implementation is sound. `denv_reference_model.py`
re-runs to a byte-identical copy of `denv_reference_output.txt`, and every
headline number in `README.md` is traceable to it.

The **mrgsolve file, however, had never been compiled.** It failed to build for
two independent reasons, and once built, the R driver was running a different
experiment from the Python reference: it delivered 5.6 times the WHO fluid
ladder, ran scenario S17's oral rehydration for the whole simulation instead of
a four-day window, and double-counted shock hours. Five defects in the R port,
two in the Shiny app, and 19 wrong PMIDs were found and fixed. Nothing in the
model's equations, parameters or claims had to change: after the repairs the
mrgsolve model reproduces the independent Python reference on **133/133**
scenario metrics.

---

## 2. What was checked

| Area | Method | Result |
|------|--------|--------|
| References | 126 entries through `scripts/validate_refs.py` (PubMed E-utilities, title match) | 19 wrong PMIDs found; all corrected or replaced |
| Reference model | `python3.12 denv_reference_model.py`, diffed against the stored output | byte-identical |
| ODE code | `mread`/`mcode_cache` build under R 4.3 + mrgsolve, g++ 13.3 | failed to build (2 defects); fixed |
| Cross-check | 19 scenarios × 7 metrics, mrgsolve vs Python/LSODA | 133/133 agree |
| Steady state | uninfected host, 14 days | ΔVp +1.9 mL, ΔVi −33.8 mL, ΔHct −0.016 % — stationary, as claimed |
| Mass balance | fluid compartments vs cumulative in−out, 336 h | residual **0.00 mL** |
| Calibration | fluid U-curve, defervescence-vs-nadir offset, ADE bell, infant age | all reproduce the README to the stated digits |
| Shiny | 18 outputs in `shiny::testServer`; app launched and driven in headless Chromium | 18/18 render; 1 table silently broken in the browser, fixed |
| Map | `dot -Tplain` counts, label-vs-parameter consistency, re-render diff | 129 nodes · 17 clusters · 226 edges; SVG current; README edge count corrected |

---

## 3. Defects found

### 3.1 The mrgsolve model did not compile (two defects)

**(a) `$ODE` locals collide with `$TABLE` captures.** mrgsolve hoists both into
one anonymous namespace, so the nine names declared `double` in `$ODE` and also
declared `capture` in `$TABLE` — `Jv`, `Jser`, `Dser`, `Pser`, `Hct`, `SV`,
`CO`, `MAP`, `PP` — made g++ refuse the translation unit with
`error: redefinition of 'capture {anonymous}::Jv'`. The `$ODE` locals now carry
a `_d` suffix.

**(b) `cmt = 0` on an event record.** The infusion-rate rows are `evid = 2`
records carrying `RCRYS`/`RCOLL`/`RALB`; they were written with `cmt = 0` and
mrgsolve stops with `event record cmt must be between 1 and 45`. They now use
`cmt = 1`, which with `amt = 0` touches no compartment.

Because of (a) the file had never run, so every number in its header block was a
comment, not a solver output. They happen to be right — they came from the
Python reference — but nothing in the R file had produced them.

### 3.2 The WHO fluid ladder delivered 37,345 mL instead of 6,685 mL

The decisive defect. mrgsolve applies a data-set record's parameter values to
the interval that **ends** at that record's time, not the one that starts there.
Verified with a two-line model:

```r
m  <- mcode("tv", "$PARAM R=0\n$CMT A\n$ODE dxdt_A = R;\n$CAPTURE R")
ev <- data.frame(ID=1, time=c(0,10,20), cmt=1, evid=2, amt=0, R=c(0,1,0))
# A = 10 at t = 10 and A = 10 at t = 30: the rate ran over (0, 10].
```

`build_events()` wrote the ladder as "rate *r* from time *t* onwards", so the
first rate — 10 mL/kg/h, intended for one hour — ran from t = 0 to t = 48 h.
Integrating `RCRYS` over the output grid gave **37,345 mL** against the ladder's
6,685 mL, and every fluid scenario was wrong in the direction of over-
resuscitation: S03 showed 0 h of shock and 3,381 mL of effusion where the
reference gives 15 h and 2,359 mL.

Every record now carries the rates in force over `(previous record, this
record]`, with a terminal record at the end of the run. The integral is exactly
6,685 mL.

### 3.3 Scenario S17 was not the scenario it claimed to be

The Python reference gives supplemental oral fluid over a window
(`tp − 72` to `tp + 96` h). The R driver passed it as the plain parameter
`RORAL`, so it ran for all 336 h — 2.3× the reference's volume, and the only
metric that disagreed after 3.2 was fixed (effusion 2,727 vs 2,533 mL).
`build_events()` now drives `RORAL` from the data set like the other rates.

### 3.4 `shock_hours` was over-counted

mrgsolve emits a second output row at every event-record time.
`sum(d$SHOCK) * 0.5` therefore counts those instants twice, adding half an hour
per event inside the shock window — S04 read 37.0 h against the reference's
34.5 h. `compare_table()` now de-duplicates times first.

### 3.5 Shiny: the scenario table rendered empty in the browser

`shiny::testServer` reported all 18 outputs as OK, and so did the plots in the
browser — but tab 9's DataTable showed
`Showing 0 to 0 of 0 entries (filtered from NaN total entries)`. The cause was a
non-ASCII column name (`min σ`), which reached DT as mis-encoded bytes. Renamed
to `min sigma`; the table now shows 19 of 19 rows. The app also carried the
S17 oral-rehydration defect of 3.3, and its scenario list was missing S15 and
S18 although the header advertises eighteen arms; both fixed.

### 3.6 References: 19 of 121 PubMed links pointed at the wrong paper

Most were off by one or two digits and landed on an unrelated article — the
Chau 2008 infant-dengue citation resolved to a paper on methicillin-resistant
*Staphylococcus aureus*, Clapham 2016 to apple-variety promoter analysis,
Zompi 2013 to adipogenesis in 3T3-L1 cells. Fourteen were corrected to the PMID
whose title matches the citation exactly. Five citations do not exist as
written and were replaced with real papers supporting the same point:

| # | Was | Now |
|---|-----|-----|
| 63 | Michels, *Imaging of the sublingual microcirculation in dengue*, AJTMH 2013 | Caixeta 2013, *Evaluation of sublingual microcirculation in children with dengue shock*, Clinics (PMID 23917674) |
| 81 | Michels, *Long-term ultrasonographic follow-up of dengue*, AJTMH 2013 | Venkata Sai 2005, *Role of ultrasound in dengue fever*, Br J Radiol (PMID 15845934) |
| 94 | Hottz, *Platelets in dengue infection*, Drug Discov Today Dis Mech 2011 | Quirino-Teixeira 2022, *Platelets in dengue infection: more than a numbers game*, Platelets (PMID 34027810) |
| 102 | Oliveira Neto, *Kidney injury in dengue*, Rev Inst Med Trop 2019 | Awad 2024, *Predictors of acute kidney injury in dengue patients*, Virol J (PMID 39300514) |
| 112 | Zhang, *Effect of paracetamol on liver injury in dengue: a review*, J Clin Pharm Ther 2020 | Vasikasin 2019, *Standard-dose paracetamol versus placebo … liver injury in adult dengue*, Lancet Glob Health (PMID 31000133) — the RCT behind scenario S15 |

Reference 119 was re-pointed from the *Weekly Epidemiological Record* issue to
the PubMed-indexed *Vaccine* version of the same WHO position paper. The five
remaining unlinked entries are a textbook, a Handbook of Physiology chapter,
the mrgsolve and LSODA software citations and an NIH white paper — correctly
left without PMIDs.

### 3.7 Scenario S10 was a duplicate of S11

`S10_antiviral_day2_illness` started the antiviral at 48 h in both R files, and
`T_PRESENT` is 48, so it was identical to S11 by construction. The Python
reference that produced the published numbers starts it at 132 h. Renamed to
`S10_antiviral_late_start` and aligned to 132 h in all five files, which makes
the published row correct and the scenario non-redundant.

---

## 4. After the repairs

```
scenario                        Hct+%   PPmin   shk_h  PLTmin  eff_mL   lact    AST
S01_primary_naive                13.2    24.6     0.0      77     480   1.03    135
S02_secondary_untreated          21.7    10.8    66.0      32    1825   4.35    556
S03_secondary_WHO_fluids         17.0    17.3    15.0      32    2359   1.09    184
...
133/133 scenario metrics agree (mrgsolve vs independent Python/LSODA reference)
```

* Uninfected host, 14 days: ΔVp +1.9 mL · ΔVi −33.8 mL · ΔTP +0.004 g/dL ·
  ΔHct −0.016 % · ΔMAP +0.012 mmHg — stationary, exactly as the README claims.
* Fluid mass balance over 336 h closes to **0.00 mL** once insensible loss is
  included. (`FLUIDBAL` deliberately omits it: it is a clinical in−out chart,
  not a conservation check.)
* The central claim holds in the R model: in the untreated secondary case the
  narrowest pulse pressure precedes defervescence by **21.5 h** and the
  haematocrit peak by **20.5 h**, with no equation shared between the two
  chains after the antibody rise.
* The fluid U-curve reproduces all eight points, interior optimum at 0.75 ×
  the ladder.
* ADE peak at 1:57, protection crossing at 1:696, infant peak age 6.34 months.
* Shiny: 10 tabs, 18 outputs, all render in headless Chromium with no console
  or page errors.

## 5. Not checked / held out

* Serotype-specific behaviour, the incubation period and paediatric
  permeability are outside the model by design (see README).
* The σ ↔ syndecan-1/hyaluronan mapping — the model's most exposed prediction —
  remains unvalidated against human data, as its author states.
* Parameter identifiability and a formal sensitivity analysis were not
  attempted; the lesion-by-lesion ablation in the README is the only
  structural sensitivity evidence.
