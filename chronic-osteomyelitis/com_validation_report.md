# Chronic osteomyelitis QSP model — validation report

**Date (UTC):** 2026-12-15 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-osteomyelitis/` · **Verdict:** PARTIAL → PASS (v1.1, 2 held-out misses recorded)

Reproduce with (R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, Graphviz 2.42.2):

```bash
Rscript com_validate.R                        # 30 structural / PK / clinical / trial checks (~2 min)
Rscript com_vp.R                              # virtual-population trial replication only
Rscript com_shiny_test.R                      # every Shiny output under testServer (80/80)
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("com_shiny_app.R")'
python3 ../scripts/validate_refs.py com_references.md
dot -Tsvg com_qsp_model.dot -o com_qsp_model.svg
dot -Tpng -Gdpi=150 com_qsp_model.dot -o com_qsp_model.png
```

---

## 1. Summary

v1 compiled and ran all 14 scenarios plus the duration sweep, and reproduced its
own README. That puts it ahead of most models in this library. All 85 PMIDs were
correct. The defects were in the science, and four of them changed the answers:

1. **The presenting patient was not a steady state.** Untreated, pus went from
   3 to 99 mL in 60 days, CRP from 85 to 131 mg/L, viable bone from 100 % to 55 %
   and perfusion from 0.37 to 0.05. Every scenario's "failure" was mixed with this
   runaway.
2. **Healthy bone had a fixed point at BM = 50, not 100.** Formation was
   `KFORM·(1 − BM/100)` and resorption `KRES·BM/100` with `KFORM = KRES`. Every
   cured arm therefore drifted to "29.6 % bone loss".
3. **Surgery could be skipped by the solver.** Debridement was a 0.25-day pulse
   inside `$ODE` (a `SOLVERTIME` window). With `hmax = 0.5`, lsoda only hit the
   window because the output grid (`delta = 0.25`) happened to land on it. With
   `delta = 7`, the same DAIR + levofloxacin/rifampicin patient relapsed instead
   of being cured.
4. **The rpoB mutant could not grow once the state was steady.** v1 placed it in
   the planktonic pool. At a true steady state neutrophil kill there (2.3/d)
   exceeds its growth (1.9/d), so rifampicin monotherapy *cured*. This reverses
   the model's central clinical message.

v1.1 fixes all four. It recalibrates the immune and bone layer so that a
low-grade chronic phenotype (CRP 25 mg/L, ESR 41 mm/h, 8.6 × 10⁷ CFU, 16 % focal
bone loss) is an exact fixed point. It strengthens rifampicin autoinduction to
match published PK, and adds a 200-patient virtual population to compare with
trial rates. One parameter (`AIMP50`) is fitted to one trial arm. **28/30 checks
pass**, and both misses are held-out trial anchors.

## 2. What was wrong with v1

### 2.1 Runaway initial condition

| State | Day 0 | Day 7 | Day 60 | Day 400 |
|---|---|---|---|---|
| log10 total CFU | 8.03 | 9.03 | 9.84 | 9.90 |
| CRP (mg/L) | 85 | 124 | 131 | 131 |
| Pus (mL) | 3.0 | 45 | 99 | 100 |
| Viable bone BM | 100 | 96 | 55 | 1.7 |
| Perfusion | 0.37 | 0.30 | 0.05 | 0.05 |

Causes:

- The biofilm carrying capacity (10⁸ CFU/cm² × 40 cm²) was 40 times the initial
  biofilm.
- Innate sensing saw the whole burden, including persisters and intracellular
  cells, so the immune response saturated.
- Osteoblast apoptosis was half-maximal at 10⁶ CFU.
- The necrosis threshold (`PERFCRIT 0.5`) sat above the initial perfusion, so
  ischaemic necrosis ran from day 0.

### 2.2 Wrong healthy bone fixed point

At OB = OB0 and OC = OC0 the bone equation gave BM* = BM0/2. Cured patients
drifted toward 50 % loss over years (29.6 % by day 400).

### 2.3 Surgery skipped by the integrator

See summary item 3. The fix is `disc_times()`, which passes `TSURG`,
`TSURG + SURGDUR/2`, `TSURG + SURGDUR`, `TREVASC`, `TABX0` and `TABX1` to
`mrgsim(add = …)` in every simulation, so the solver always stops at each
discontinuity. The Shiny app and the VP both use it.

### 2.4 Weak rifampicin autoinduction

The ratio of day-14 to day-1 AUC was 0.97 (published 0.5–0.85). The linezolid AUC
ratio with rifampicin was 0.87 (published about 0.6–0.8).

### 2.5 Things that were right

- Thiele-modulus penetration (checked exactly against tanh(φ)/φ).
- Bone:plasma ratio equals `ARBS` at full perfusion.
- Drug mass balance (CL × AUC = dose to 0.01 %).
- Vancomycin, levofloxacin and linezolid PK.
- The growth-dependent killing law and the local-depot result.
- All 85 references (PMID, title, first author and year).

## 3. Changes in v1.1

| Parameter / structure | v1 | v1.1 | Reason |
|---|---|---|---|
| `BFDENS` | 1e8 /cm² | 3e6 /cm² | Implant biofilm densities of 10⁵–10⁷ CFU/cm²; biofilm at capacity at the chronic state |
| Innate sensing | all CFU | planktonic + 5 % of biofilm/persister/mutant (`FSENSBF`) | Biofilm is largely immune-silent; gives CRP in the tens |
| `KBPAMP` | 1e7 | 5e7 | Sensed-burden scale |
| `KAPOP`, `KAPO50` | 0.5/d, 1e6 | 0.02/d, 1e7 | Osteoblasts at 91 % rather than 20 % in chronic OM |
| Bone equation | `KFORM(1−BM/BMMAX)` − `KRES·OC·BM/BM0` | `KFORM·BM0·OB/OB0 − KRES·(OC/OC0)·BM` | Healthy fixed point at BM0; `BMMAX` removed |
| `KFORM = KRES` | 0.10 | 0.010 /d | Local remodelling time constant of about 100 d |
| `PERFCRIT` | 0.50 | 0.35 | No ischaemic necrosis at the chronic state; still on under PAD |
| `KSEQP`, `KPUS` | 0.010, 2.0 | 0.055, 1.0 | Sequestrum 1.5 cm³ and pus 2 mL at the fixed point |
| rpoB mutant | planktonic | biofilm (capacity, exposure, immune access, detachment/dormancy) | Rifampicin monotherapy selects resistance from a steady state |
| `BINDS`, `EC50IND` | 0.35, 1.0 | 1.0, 0.5 | Rifampicin day-14/day-1 AUC 0.76 |
| linezolid `AINDS` | 0.35 | 0.60 | Linezolid AUC ratio with rifampicin 0.78 |
| AKI | Hill n=1, `AUCTOX50` 33 | Hill n=4, 45 mg·d/L | −6 % eGFR at AUC 620; −19 % at about 1,000 mg·h/L |
| `EMAXALT` | 3.0 | 0.5 | Mean ALT doubled with rifampicin (25 → 51) in v1; hepatotoxicity is uncommon |
| `AIMP50` | 5 cm² | **40 cm²** | **The only fitted parameter**, fitted to the Zimmerli 1998 FQ-alone arm (58 % cure) |
| Initial condition | hand-set | the untreated fixed point (20,000-day integration) | Drift below 0.01 % per year |
| `disc_times()` | — | new | Solver stops at the surgery and therapy discontinuities |
| `com_vp.R` | — | new | 200-patient virtual population (debridement, host, MIC, CL, wake-up rate) |

## 4. Results (`com_validation_results.csv`)

| ID | Type | Check | Model | Target | |
|---|---|---|---|---|---|
| S1 | structural | 47 ODEs, compiles | 47 | 47 | PASS |
| S2 | structural | untreated fixed point, max drift / y | 3.3e-5 | < 0.5 % | PASS |
| S3 | structural | uninfected bone fixed point | BM 99.97, PERF 1.000 | BM 99–101 | PASS |
| S4 | structural | drug A mass balance | 1000.0 mg | 990–1010 | PASS |
| S5 | structural | bone:plasma AUC = ARBS at PERF 1 | 0.150 | 0.15 ± 5 % | PASS |
| S6 | structural | Thiele η in `$TABLE` | exact | exact | PASS |
| P1 | PK | vancomycin 1.25 g q12h AUC24 | 624 | 400–700 (Rybak 2020) | PASS |
| P2 | PK | levofloxacin 750 mg AUC24 / Cmax | 93 / 7.8 | 80–125 / 7–13 (Chow 2001) | PASS |
| P3 | PK | linezolid 600 mg bid AUC24 / Cmin | 171 / 3.0 | 150–300 / 2–8 (Stalker 2003) | PASS |
| P4 | PK | linezolid AUC ratio with rifampicin | 0.78 | 0.55–0.85 (Bock 2023) | PASS |
| P5 | PK | rifampicin AUC day 14 / day 1 | 0.76 | 0.50–0.85 (Smythe 2012) | PASS |
| P6 | PK | rifampicin 450 mg Cmax | 4.3 | 4–12 | PASS |
| C1 | clinical | untreated CRP / ESR | 25 / 41 | 10–50 / 30–70 | PASS |
| C2 | clinical | antibiotics without surgery do not cure | 7.9 log | > 6 | PASS |
| C3 | clinical | radical debridement + removal + 6 wk cures | < −6 | < 0 | PASS |
| C4 | clinical | rifampicin monotherapy: rpoB takeover | 100 % resistant | > 50 % | PASS |
| C5 | clinical | partner prevents resistance | < −6 log | < 0 | PASS |
| C6 | clinical | local beads: 878 mg/L in wound fluid, no cure | 7.9 log | no cure | PASS |
| C7 | clinical | CRP normalises before ESR | d5 vs d20 | CRP < 42 d, ESR later | PASS |
| C8 | clinical | bone recovers after cure | 99.4 | > 90 | PASS |
| T1 | clinical | vancomycin AUC about 600: eGFR fall | 6.3 % | < 15 % | PASS |
| T2 | clinical | vancomycin 2 g q12h: eGFR fall | 18.5 % | > 15 % | PASS |
| T3 | clinical | linezolid 6 wk: platelet fall | 13 % | 10–40 % (Gerson 2002) | PASS |
| T4 | clinical | rifampicin ALT | 29 U/L | < 60 | PASS |
| V1 | **trial-fit** | Zimmerli 1998 FQ alone, cure | 56 % | 45–70 % (obs 58 %) | PASS |
| V2 | trial-held | Zimmerli 1998 FQ + rifampicin, cure | 100 % | ≥ 85 % (obs 100 %) | PASS |
| V3 | trial-held | OVIVA oral − IV failure | 1.0 pp | < 7.5 pp (obs −1.4) | PASS |
| V4 | trial-held | OVIVA 1-y failure per arm | 1.0 / 0.0 % | 8–22 % (obs 14.6 / 13.2) | **MISS** |
| V5 | trial-held | DATIPO 6 wk > 12 wk failure | 1.0 vs 0.5 % | ≥ 4 pp (obs 18.1 vs 9.4) | **MISS** |
| V6 | trial-held | DFO with PAD: revascularisation helps | 18 % → 1 % | lower | PASS |

**Why V4 and V5 miss.** The model's failure is *S. aureus* relapse from the
reservoir and nothing else. The trial failure rates also include:

- reinfection;
- other organisms (Gram-negatives, CoNS, *Cutibacterium*) and culture-negative
  infection;
- rifampicin not given, stopped or not tolerated;
- adherence.

With rifampicin, the model clears the reservoir in under 4 weeks for almost
every virtual patient. It therefore under-predicts absolute failure by more than
tenfold and cannot show DATIPO's duration effect. Fitting the VP spread to those
rates would hide this rather than explain it, so the misses are left standing.

## 5. Shiny app

- The app sources the model file, so it inherits every fix.
- The initial SEQ and PERF sliders now default to the fixed point (1.5 cm³, 0.61).
  v1 defaulted to 2.0 and 0.37, which are not a steady state.
- `com_shiny_test.R` renders all 23 outputs in 4 input states, including the
  scenario and sweep buttons: **80/80**.
- The app was launched with `shiny::runApp` and viewed in headless Chromium. The
  summary and bone/perfusion tabs rendered with no `.shiny-output-error`. The one
  console error is the favicon 404.

## 6. References

- `scripts/validate_refs.py` mis-parses this file's format (**bold title**
  (Author). *Journal*): it reads the journal as the title and reports 81 false
  mismatches.
- A direct check of each bold title, first author and year against PubMed
  esummary confirms **85/85**.
- Three PK calibration sources are added: Chow 2001 (PMID 11408234), Stalker 2003
  (PMID 14531724) and Smythe 2012 (PMID 22252827). The total is now **88/88**
  verified.

## 7. Mechanistic map

- The DOT file renders cleanly (159 nodes, 15 clusters).
- Biofilm → PAMP is now dashed and marked immune-silent (5 % visibility).
- The planktonic → PAMP edge is the main signal.
- The rpoB mutant is drawn inside the biofilm (its main supply).
- A new node, the implant-associated local granulocyte defect
  (`AIMP50 = 40 cm²`, fitted to Zimmerli 1998), inhibits neutrophil access.
- SVG and the 150-dpi PNG are re-rendered.

## 8. Remaining limitations

- Failure means *S. aureus* relapse only (see V4 and V5).
- There is no acute → chronic transition, so the harm of delayed surgery is not
  represented. S11 at day 2 and at day 120 now give the same result; v1's
  difference came from the runaway initial condition.
- Rifampicin monotherapy after even a 1.5-log debridement cures deterministically.
  It removes the ~2 pre-existing mutants. Mutant emergence near one CFU is a
  stochastic process, and this ODE cannot represent it.
- Long-term clindamycin suppression barely moves the chronic equilibrium (CRP
  25 → 21). The clinical success of suppression (symptom control in most
  patients) is not reproduced.
- Healthy CRP is 8.3 mg/L, which is near the upper limit of normal.
