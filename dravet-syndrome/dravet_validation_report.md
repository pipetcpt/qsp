# Dravet Syndrome QSP Model — Validation Report

**Date (UTC):** 2026-12-17
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Verdict:** PASS (v1.1 — four defects fixed, no rebuild required)
**Environment:** R 4.3.3, mrgsolve 2.0.1, shiny 1.16.1, DT 0.34.0,
Graphviz 2.42.2, Python 3 (stdlib only), headless Chromium via Playwright.

---

## Summary

This is the first model in the series that compiled and ran correctly on the
first attempt. All 17 diagnostics passed, all 21 scenarios ran, the two
independent implementations (mrgsolve/LSODA in compiled C++ and a
dependency-free fixed-step RK4 twin in Python) agreed with each other and with
the README, and all 154 references resolved correctly against PubMed.

The defects found were real but none of them invalidated the model's
conclusions. Three of the four were in presentation layers — the trial-style
read-out, a captured output, and the dashboard — rather than in the equations
that produce the central result.

---

## 1. References — 154/154 verified

Every PMID was fetched from the NCBI E-utilities `esummary` endpoint and its
title compared with the citation. **All 154 matched** (score 1.0 for every
entry); nothing was corrected.

**But they had never actually been checked before.** `scripts/validate_refs.py`
only parsed reference blocks beginning `N. `, and this file writes its
references as markdown bullets. Run against it before this session the script
found **three** "references" — three stray prose bullets from a limitations
section — and reported `0/3 verified` without ever contacting PubMed. Twenty
reference files in the library are written this way, including
`distal-renal-tubular-acidosis/` which was validated the day before.

The script was extended rather than the file reformatted:

- `parse_refs()` now counts numbered versus bulleted PubMed-linked entries and
  dispatches to a bullet parser when bullets dominate.
- The bullet parser keeps a citation wrapped over two lines together, and
  discards bullets that carry no PubMed link, so prose notes are not reported
  as missing PMIDs.
- Nested annotation sub-bullets (`  - **Calibration anchor.** ...`) are
  separate blocks, not continuations of their parent. Folding them in made the
  bolded annotation look like the title and flagged 7 of 154 correct entries.
- For bullet entries the single-asterisk italic chunk is taken as the title
  directly. The sentence split used for numbered citations breaks any title
  containing `". "` — here, four titles with a colon-and-period subtitle.

Re-run on `distal-renal-tubular-acidosis/drta_references.md` as a cross-check
the fixed script reports **412/412 verified**, so the earlier bullet-file
records stand; they were simply never machine-checked.

## 2. ODEs and units

44 states. Checked by hand against the parameter table and confirmed against
the integrated output:

| Quantity | Closed form | Model |
|---|---|---|
| Clobazam Css | `0.5 × 0.90 / 2.25` = 0.200 mg/L | 0.196 |
| Norclobazam Css | `0.85 × 0.5 × 0.90 / 0.239` = 1.600 mg/L | 1.600 |
| Valproate Css | `30 / 0.43` = 69.8 mg/L | 68.8 |
| Stiripentol Css (Michaelis-Menten) | `45 = 90·C/(10+C)` → 10.0 mg/L | 9.89 |
| Fenfluramine Css | `0.7 × 0.75 / 9.55` = 55.0 ng/mL | 54.2 |
| Lamotrigine Css on valproate | UGT inhibition `1/(1+69.8/45)` → 7.4 mg/L | 7.00 |

Units are consistent throughout (days, mg/kg, L/kg, L/day/kg → mg/L). Total
clobazam clearance is conserved when the CYP3A4 state moves, because only the
formation fraction is scaled. The antisense ceiling `ALLELE/(1−PE_FRAC)` is
arithmetic and is reached from the intact allele only, as claimed.

The untreated baseline is a near-steady state: the same measurement 100 days
later drifts **+2.3%**, from kindling and chronic interneuron attrition. That
drift is small, is disclosed by the model's own output, and is the reason every
no-add-on arm reports a reduction of about −2%.

**Defect 1 — the ketogenic diet was unmeasurable.** `KETO` entered the
protection term from `t = 0`, but the trial-style read-out compares a baseline
window (days 14–42) with a maintenance window (days 56–140). A constant
intervention lowers both equally, so scenario 20 reported the best
non-pharmacological intervention in the file as **−1.4%** — worse than
placebo. Fixed by adding `KETO_T0` (default 42, the same day the other add-ons
start) in both implementations. Scenario 20 now reads:

```
baseline 15.00 → treated 10.04, reduction 33.1%
```

which is where `EMAX_KETO = 0.22` and the roughly one-in-three responder rate
in the ketogenic-diet literature put it.

**Defect 2 — `$TABLE` did not mirror `$ODE`.** The captured `PROT` omitted the
adenosine term that `prot_ind` includes. It is numerically identical today only
because `EMAX_ADEN` is deliberately zero; the moment anyone set it, the
captured `EI` and `MCSF` would have stopped describing the hazard that was
actually integrated. The term was added, and `$TABLE` now also honours
`KETO_T0`.

Neither fix changed any other number: the full scenario table is byte-identical
apart from row 20, and the Python twin's output is unchanged.

## 3. Code — compiles and runs

```
Building dravet ... done.
17 of 17 diagnostics passed
```

All 21 scenarios ran (4.2 s wall clock for the whole file). The diagnostics
cover the six steady-state exposures, the three measured drug-drug
interactions, the three fitted efficacy anchors, the two withheld dose arms and
the two structural capacity targets.

## 4. Calibration

| Arm | Model | Observed | Source |
|---|---|---|---|
| [FIT] Stiripentol 50 mg/kg/day | 75.9% | 76.0 | STICLO (PMID 11089822) |
| [FIT] Fenfluramine 0.7 mg/kg/day | 55.7% | 55.7 | Study 1 (PMID 31862249) |
| [FIT] Cannabidiol 20 mg/kg/day | 22.2% | 22.2 | GWPCARE1+2 |
| [PRED] Fenfluramine 0.2 mg/kg/day | 24.0% | 23.1 | Study 1 |
| [PRED] Cannabidiol 10 mg/kg/day | 20.3% | 21.8 | GWPCARE2 |
| Norclobazam × on cannabidiol | 5.72 | ~6.0 | Geffrey 2015 (PMID 26114620) |
| Clobazam × on cannabidiol | 1.61 | ~1.6 | Geffrey 2015 |
| Norclobazam × on stiripentol | 2.48 | ~2.5 | Jullien 2015 (PMID 25503589) |

The sodium-channel-blocker sign flip reproduces in both implementations
(−8.4% in a healthy host, +1400.2% in Dravet, same drug and dose), and the
README already states that the magnitude is not calibrated and only the sign
and the dose-dependence are claims.

**Recorded miss (pre-existing, not introduced here):** the virtual population
puts 93% of patients over the 50% stiripentol responder line against 71% in
STICLO and reaches nobody at seizure freedom against 9/21 observed. The model
has no non-responder subpopulation. The README states this.

**README drift corrected.** Most numbers on the page reproduced exactly, but
twelve had drifted from an earlier parameter set: the Study 1504 enrichment
triple (8.5/52.1%/55% → 8.4/52.7%/57%), two cells of the headroom table, the
therapeutic-index table (the zorevunersen row was the worst, 9.17/+40.4% →
9.40/+38.8%), three cells of the dose-sparing table and "94%" → "93%". All now
match the committed runs.

## 5. Shiny — 22/22 outputs render, 12/12 tabs load

Every output rendered under `shiny::testServer`, then the app was served on
127.0.0.1 and all twelve tabs were visited in headless Chromium: **zero page
errors, zero console errors**, every plot and table drawn.

**Defect 3 — the long-horizon tab silently stopped all treatment.** The dosing
records were built once for `input$tend` (the slider, default 140) but tabs 9
and 12 simulate past it — tab 12 to at least day 1095. The patient therefore
came off clobazam, valproate and the add-on on day 140, partway through the
five-year plot that reports developmental quotient, cumulative seizures and
SUDEP risk. Replaced the `regimen()` reactive with `build_regimen(tend)`, which
each tab calls at the horizon it actually runs over.

**Defect 4 — the central-result tab printed nonsense by default.** Tab 7
divides the single-route reductions by the two-route total. With no add-on
selected — the app's default state — that total is the ~−2.3% observation-window
drift, and the tab announced "the CYP-inhibition route accounts for 100.0% of
the total effect and direct target engagement for 100.0%". Only stiripentol and
cannabidiol have both a PK and a PD route, so the tab now says so and declines
to decompose when neither is on board. With cannabidiol 20 it reproduces the
command-line decomposition exactly (22.2% total; 4.5% PK, 20.2% share; 16.5%
PD).

Also fixed: the Hashi 2015 reference line on the headroom plot sits left of
every simulated point, so its label was clipped at the panel edge.

## 6. Map

211 nodes, 22 subgraph clusters, renders cleanly. Inhibition is drawn with
`arrowhead=tee` in 32 places and each was checked against the corresponding
term: thermal loss of Nav1.1, benzodiazepine tolerance on GABA gain, CYP
inhibition on the enzyme states, the independent-protection sum on E:I, the
antisense on the poison exon, and the sodium-channel blocker on interneuron
sodium reserve are all correctly signed.

One edge was wrong: `KD_mech -> EI_ratio` was a plain arrow although the
ketogenic diet enters through the same protection sum as `INDEP_sum`, which is
correctly a tee. Corrected, and the SVG and 150 dpi PNG re-rendered.

## 7. What was not changed

The equations that produce the model's central result — the norclobazam
headroom argument and the PK/PD decomposition — were not touched. Nor were any
parameter values, the reference file, or the scenario list beyond the ketogenic
diet's start day.
