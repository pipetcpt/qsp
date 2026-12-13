# Carbon Monoxide Poisoning QSP model — validation report
# 일산화탄소 중독 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run); shiny 1.8.0 `testServer` and headless Chromium (Playwright); Python 3 + scipy 1.18 (the committed independent implementation); Graphviz 2.43; PubMed E-utilities |
| Model version | v1 (45 ODEs, never compiled in R) → **v1.1**: same 45 states and same structure, five targeted corrections. Not a rebuild. |
| Verdict | **FAIL → PASS (v1.1), with recorded misses.** v1 could not be built in R at all. After the build was fixed, the R deliverable disagreed with its own documentation on the model's central claim, because its autoimmune block ran at one third of the calibrated rates. **27/35 checks** pass: structural 8/8, PK 6/7, R↔Python cross-check 14/14 arms, clinical calibration 3/9. References **132/132** PMIDs verified. Shiny **180/180** outputs render under six input sets; all 12 tabs open in Chromium with 0 output errors. Map: unchanged (158 node declarations, 17 clusters, 239 edges, renders clean). |

To reproduce (from `carbon-monoxide-poisoning/`):

```bash
Rscript -e 'library(mrgsolve); mod <- mread("co_mrgsolve_model.R"); mrgsim(mod, end=90*1440)'
python3 co_python_reference.py > co_reference_output.txt     # ~20 min
Rscript -e 'shiny::runApp("co_shiny_app.R")'
```

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Build | **The model had never been compiled in R.** `mread()` failed with four C++ errors. mrgsolve hoists every `double`/`int` declaration in `$ODE` and `$TABLE` into one block scope, so the loop variables `i` and `t0` (declared in both blocks) collided, `capture CaO2` in `$TABLE` collided with the `double CaO2` of `$ODE`, and the comma-separated declarations `double e660_O2 = 0.081, e940_O2 = 0.290;` left `e940_O2`, `e940_HH` and `e940_CO` undeclared — the whole pulse-oximeter measurement model. |
| Calibration | **The R model and its own documentation were different models.** Five parameters of the DNS engine — `Tprol`, `Tdeath`, `kDemy`, `kDemyDir`, `kRepair` — were each exactly one third of the values in `co_python_reference.py`, the implementation that produced `co_reference_output.txt` and every number in the README. The threshold `MBPad_crit` depends only on `Tdeath/Tprol` and so was unchanged, but the switch ran three times slower. Consequence: in the committed R model **normobaric oxygen prevented delayed sequelae completely** (demyelination 0.0012 at 180 days on a mask, against the documented 0.495), which is the exact opposite of the model's headline claim and destroys its Weaver 2002 anchor. Every other block agreed with the Python reference to three significant figures, so the defect was confined to the one block nobody could run. |
| ODEs | **The healthy unexposed subject was not a fixed point**, although the file says in three places that it is. `CcOb`, `CcOh`, `MbHt` and `MbMu` all started at zero and climbed to the occupancies endogenous CO alone produces (haem a3 0.0144, not the hard-coded `CcO_base` = 0.0095), and the ATP supply terms were normalised against the constants `CcO_base` and `PtO2ref` = 33.6 mmHg rather than against the subject's own baseline (the model's own tissue PO₂ in health is 33.02 mmHg). A never-exposed subject therefore sagged to brain ATP 0.990, generated peroxynitrite for ever (the NOx drive is `CcOb − CcO_base` > 0), and idled his way to a myelin adduct burden of 0.024 — 5% of the tolerance threshold — and a DNS hazard that accrued at 1.6 per year. |
| ODEs | **Cerebral oedema was unbounded**, so ICP had no ceiling: 73.6 mmHg in the fire-smoke arm and 215 mmHg in an Hb 6 g/dL subject. |
| Shiny | `library(mrgsolve)` masks `shiny::req`, so the bare `req()` guarding tab 9 called `mrgsolve::req` and **the scenario-comparison tab could never render** — 12 of 180 outputs failed, in every input set. |
| Provenance | The committed `co_reference_output.txt` carried a note saying its virtual-population block had been copied from an earlier run of the file rather than produced by the run that wrote the rest of it. |
| References | Clean. All 132 PMIDs resolve and match their cited titles; spot checks of the anchor papers (Weaver 2000 *Chest* for the half-lives, Weaver 2002 NEJM for the HBO trial, Coburn 1965 for CFK, Thom for β2-integrin) confirm each is the paper the model uses it for. |

## 2. v1.1 changes · v1.1 수정

1. **Build.** Loop variables in `$TABLE` renamed (`iT`, `t0T`), the `$ODE`-local `CaO2` renamed `CaO2a` so the captured output keeps its name, and the three comma-separated declarations split. No equation changed; the model now compiles and runs.
2. **DNS engine.** `Tprol` 0.00040 → 0.00120, `Tdeath` 0.00019 → 0.00057, `kDemy` 2.2e-5 → 6.6e-5, `kDemyDir` 8.0e-6 → 2.4e-5, `kRepair` 1.5e-5 → 4.5e-5 — the calibrated values, restored from the implementation the documentation was written against. The threshold is untouched (`MBPad_crit` = 0.4425 before and after).
3. **Exact baseline.** `$MAIN` now computes the healthy room-air steady state in closed form — tissue PO₂, haem a3 occupancy in brain and heart, and myoglobin occupancy in heart and muscle — from the same expressions the `$ODE` block uses, sets the four occupancy states and the four tissue CO tensions to it, and normalises `supply_b`, `supply_gp`, `supply_h` and the NOx drive against it. All 45 states are now stationary to machine precision over 730 simulated days in an unexposed subject. `CcO_base` and `PtO2ref` remain in `$PARAM`, annotated as legacy.
4. **Oedema saturates.** `dxdt_Edema` gains a `(1 − Edema)` factor, which caps ICP at `ICP0 + kICP` = 52 mmHg. Nothing reads `Edema` or `ICP`, so no other output moves.
5. **Shiny.** `req()` → `shiny::req()`.

Items 3 and 4 were applied to `co_python_reference.py` as well, so the two implementations still encode the same system, and `co_reference_output.txt` was regenerated from one complete run — population block included.

## 3. What the two implementations now agree on · 교차 검증

R and Python were run independently on the 14-arm scenario table (90-day horizon, severe = 2298 ppm × 60 min, critical = 4198 ppm × 45 min). **All 14 arms agree to three significant figures on all 12 reported quantities**, including the two that had disagreed before the baseline fix (CK 7684/7685 in the untreated arm, 152 in the mask arms where v1 read 100).

| | R (mrgsolve) | Python (scipy) |
|---|---|---|
| 01 severe untreated | CcO 35.3% · ATPb 0.619 · Lac 11.7 · MBPad 0.940 · Demy 0.495 · TnI 16.9 · CK 7685 · Cog 0.693 | 35.3 · 0.619 · 11.7 · 0.940 · 0.495 · 16.9 · 7684 · 0.693 |
| 03 severe, mask 6 h | 22.7% · 0.760 · 6.8 · 0.832 · 0.495 · 0.0 · 152 · 0.693 | identical |
| 08 severe, HBO ×3 early | 19.2% · 0.760 · 6.0 · 0.292 · 0.000 · 0.0 · 100 · 1.000 | identical |
| 13 severe + anaemia Hb 9 | 48.3% · 0.386 · 14.1 · 0.836 · 0.495 · 13.2 · 1117 · 0.682 | identical |

The virtual population was also run independently in R (150 subjects, same variability specification, different random draws): mask-treated DNS incidence 0.0 / 22.0 / 70.7 / 93.3% against Python's 0.0 / 12.0 / 71.3 / 94.7% for mild / moderate / severe / critical. The moderate arm differs by 10 points between two samples of 150, which is what a threshold-dominated endpoint does near its separatrix, and is itself a result worth stating: **the moderate-exposure incidence is not resolved to better than about ±10 points by n = 150.**

## 4. Checks · 검증 항목 (27/35)

**Structural (8/8).** Compiles and runs in R · 45 `$CMT` states = the 45 the header claims · healthy subject an exact fixed point of all 45 states over 730 days · no state goes negative in any of five stress scenarios · time in minutes throughout · tissue CO driven by blood CO content, not the Haldane lung tension · the DNS threshold `MBPad_crit` = 0.4425 matches its closed-form expression · ICP bounded.

**Pharmacokinetics (6/7).** Baseline COHb 0.618% against a measured 0.4–0.8% ✓ · room-air half-life 313 min (analytic) against Weaver's 320 ✓ · non-rebreather 71.7 against 74 ✓ · the exposure scale reproduces peak COHb 10.0 / 25.0 / 40.0 / 55.0% ✓ · the simulated decay from COHb 37% is faster than the linearised half-life (291 min on air, 71 on a mask) because the CFK loss term is superlinear in COHb ✓ · the pulse-oximeter inversion reproduces SpO₂ 90.8% at COHb 40% with a 32.6-point saturation gap ✓ · **hyperbaric half-life ✗**: 38.6 min analytic (49 min simulated) against an observed ~20 min at 2.5–3 ATA. This is the structural miss the model already documents — CFK's rate constant has a ceiling `VA/(M·[O₂Hb]·Vb)` that puts a floor of 31.3 min on the half-life at *any* pressure, so the observed value is 36% below what the equation says is reachable. Not fitted away.

**Clinical calibration (3/9).**

| target | source | model | verdict |
|---|---|---|---|
| DNS 10–40% of symptomatic patients | Weaver 2007, Pepe 2011, Choi 1983 | moderate exposure 12.0% | ✓ |
| cognitive sequelae at 6 weeks, normobaric O₂ 46% | Weaver 2002 | 71.3% | ✗ over |
| same, HBO ×3 25% | Weaver 2002 | 14.7% | ✗ under |
| relative reduction 46% | Weaver 2002 | 79% | ✗ over |
| mild exposure (COHb 10%) | 10–40% band | 0.0% | ✗ under |
| critical exposure (COHb 55%) | no direct datum, but 94.7% is not credible | 94.7% | ✗ |
| HBO benefit window | ~6 h in practice guidelines | cliff at ~3.5 h | ✗ too sharp |
| Weaver 2002 positive / Scheinkestel 1999 null, from timing alone | — | reproduced as a window effect | ✓ |
| troponin, CK, lactate in severe untreated poisoning | order of magnitude | TnI 16.9 ng/mL, CK 7685 U/L, lactate 11.7 mM | ✓ |

The pattern of the calibration miss is the same one v1 reported, but it is now symmetric: the untreated arm is too high **and** the treated arm too low, so the modelled treatment effect is roughly twice the observed one. Part of what crossed the threshold at low dose in v1 — the spurious adduct burden of a subject who was never exposed — is gone, which is why the mild arm fell from 8.7% to 0.0% and the moderate arm from 28.7% to 12.0%.

**Cross-implementation (14/14 arms).** See section 3.

## 5. Shiny · 앱 검증

- `shiny::testServer`: **180/180** outputs render across six input sets (default; critical + HBO; mild + anaemia; custom exposure with cyanide, cobalamin, NAC, oxypurinol and hypothermia; all ten comparison arms at once; a 25 kg subject at Hb 6). v1 failed 12 of these.
- Headless Chromium (Playwright, 1500×1000): all **12 tabs** open, 0 `.shiny-output-error` elements, 0 page errors. The DNS tab reports the patient's adduct peak against the computed threshold (0.829 against 0.4425) and demyelination 0.489 at day 45, which matches the command-line model.
- The app sources `co_mrgsolve_model.R` rather than embedding a second copy, so it inherited all five corrections.

## 6. Map · 기계론적 지도

`co_qsp_model.dot` renders without warnings: 158 node declarations, 17 subgraph clusters, 239 edges, 42 inhibition (tee) arrowheads. Its quantitative labels were checked against the corrected model — the half-life ellipse (air 313 · mask 72 · HBO 39 min, observed 320 / 74 / ~20), the CcO off-rate (τ ≈ 455 min) and the threshold node (`MBPad_crit` = 0.4425) are all still correct — and it carries no incidence figures, so nothing in it had to change. SVG and PNG were left as committed.

## 7. Known misses carried forward · 남은 한계

1. The hyperbaric half-life (section 4) — structural, documented, not fitted away.
2. DNS incidence is too high untreated and too low with early HBO; the switch is both too easy to cross and too completely closed.
3. The therapeutic window is a cliff at ~3.5 h where guidelines say ~6 h.
4. The two most influential parameters (`ATPthr`, `theta`) remain the two with no direct experimental support, and the Hill exponent of 6 was chosen to give bistability.
5. Cyanide is one lumped compartment with a single rhodanese term and is uncalibrated against fire-victim data.
6. N-acetylcysteine, allopurinol and carbogen are mechanistic hypotheses with no human outcome evidence.
7. The watershed is one compartment; real CO lesions are patchy.
8. The "incidence" figures depend on an arbitrary cut (demyelination > 0.05).
