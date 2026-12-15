# CSU QSP 모델 검증 보고서 · Validation Report

**Date (UTC)**: 2026-12-15
**Model**: Chronic Spontaneous Urticaria (`chronic-urticaria/`)
**Validated by**: Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Environment**: R 4.3.3, mrgsolve 2.0.1, g++ 13.3.0, Graphviz `dot`, Chromium/Playwright
**Verdict**: **FAIL → PASS (v2.0 rebuild, 1 held-out miss recorded)**

Reproduce with:

```bash
Rscript csu_validation.R                      # 42 structural + calibration checks
python3 ../scripts/validate_refs.py csu_references.md
shiny::runApp("csu_shiny_app.R")
```

Saved output: [`csu_reference_output.txt`](csu_reference_output.txt).

---

## 1. v1 모델은 한 번도 실행된 적이 없다 (v1 had never been run)

`csu_mrgsolve_model.R` (2026-06-24) did not compile:

```
490:19: error: expected initializer before 'CONC_OMA'
  490 |   capture CONC_AH CONC_OMA CONC_DUP CONC_BTK
```

`capture a b c` on one line is not mrgsolve syntax — `capture` declares a
single variable (`capture x = ...;`), and several names are declared in a
`$CAPTURE` block. All three `capture` lines were written this way, so the
model never built, and nothing downstream of it had ever produced a number.

`csu_shiny_app.R` carried a **second, separately written copy** of the same
model with the same three lines, so the dashboard could not start either.

## 2. 패치 후 드러난 기전적 결함 (what the patched v1 actually did)

Replacing the `capture` lines with a `$CAPTURE` block made v1 build. It then
described a disease that does not exist:

| Observation (patched v1) | Expected |
|---|---|
| Baseline UAS7 = **15.0** | 30 (the file's own `UAS7_0` parameter) |
| Untreated UAS7 rises to 30.8 at week 1, falls back to 15.1 by week 8, flat thereafter | a chronic, slowly remitting disease |
| Free IgE falls from 300 to 0.30 nM **with no drug** | stable |
| Omalizumab 300 mg q4w: UAS7 15.048 vs 15.059 untreated | ΔUAS7 ≈ −21.7 (ASTERIA II) |
| Dupilumab: no effect on any state | ΔUAS7 ≈ −20.5 (CUPID A) |

Root causes:

1. **The baseline was not a steady state.** `$MAIN` set `IgE_free_0 = IgE0 =
   300`, but the free-IgE equation's own steady state is
   `ksyn_IgE/kdeg_IgE = 0.0015/0.005 = 0.30` nM. Free IgE therefore collapsed
   by 99.9 % on its own, and with it the whole disease. The same was true of
   `MC_primed_0`, `Hist_skin_0` and the UAS7 map, so no state in the model
   started where the file said it did.
2. **Omalizumab could not matter.** Because free IgE had already fallen to
   0.1 % of baseline without any drug, there was nothing left for the drug to
   suppress. The 0.01-point difference in UAS7 was numerical noise.
3. **Dupilumab was not wired to anything.** `E_DUP_IL4` and `E_DUP_IL13` were
   computed in `$ODE` and never used: there were no IL-4 or IL-13
   compartments. `ksyn_IL4`, `kdeg_IL4`, `ksyn_IL13`, `kdeg_IL13`, `keo_in`,
   `keo_out`, `Eo0`, `kUAS_H`, `kUAS_IL31` and `kprime_IL33` were all declared
   and never read.
4. **A dimensional error in the IgE-binding term.** `dxdt_OMA_c` subtracted
   `kbind_OMA * C_OMA * IgE_free`, a quantity in nM/h, from a compartment
   carrying mg, with no molar conversion anywhere. `IgE0 = 300` was annotated
   "nM … ~300 IU/mL equiv", but 300 IU/mL of IgE is 3.8 nM, not 300 nM — a
   79-fold conflation of the two units.
5. **Mass balance was broken.** `MC_primed_0 = MC0 = 1.0 = FcεRI_tot`, so the
   free-receptor pool `(FcεRI_tot − MC_primed − MC_act)` started at zero and
   went negative as soon as mast cells activated.
6. **The UAS7 map did not reproduce its own baseline.** At t = 0,
   `UAS7 = UAS7_0 × (0.5·0 + 0.3·1 + 0.2) = 0.5 × UAS7_0`, i.e. 15 rather
   than the stated 30.

v1 was not repairable by parameter adjustment and was rebuilt.

---

## 3. v2.0 재구축 (the rebuild)

30 ODE compartments, 5 drug classes. The structure follows the pathway the
disease actually runs on:

```
free IgE  ──arms──▶ FcεRI on skin mast cells ──▶ mast-cell activation
   ▲                        ▲                            │
omalizumab               type-2 priming                  ├──▶ histamine ──H1──▶ hives (HSS)
(sequesters)            (IL-4/IL-13/IL-33)               │                └──▶ itch  (ISS)
                              ▲                          ├──▶ IL-31 ──────────▶ itch  (ISS)
                         dupilumab                       ├──▶ basophils, eosinophils, D-dimer
                                                         ▲
                              remibrutinib (covalent BTK) ┘   ciclosporin (calcineurin)
```

Compartments: 12 PK (cetirizine ×2, omalizumab ×3, dupilumab ×3,
remibrutinib ×2, ciclosporin ×2) and 18 PD (free IgE, IgE:omalizumab complex,
free FcεRI, armed FcεRI, BTK occupancy, mast-cell activation, skin and plasma
histamine, IL-4, IL-13, IL-31, IL-33, basophils, eosinophils, D-dimer, ISS,
HSS, disease drive).

Design decisions worth recording:

- **Everything is a true steady state.** `$MAIN` derives `ksyn_IgE` and
  `ksyn_R` analytically from the other parameters so that the untreated
  patient is stationary to 2 × 10⁻¹¹ relative drift over 52 weeks. This is
  checked, not assumed (`csu_validation.R`, section 2).
- **Units are explicit.** IgE is in nM with the conversion stated
  (1 IU/mL = 0.0126 nM; baseline 103 IU/mL = 1.30 nM); omalizumab is carried
  in mg and converted to nM where it binds IgE. Target-mediated disposition is
  deliberately omitted and the reason is quantified in the code: total IgE
  (1.3 nM ≈ 0.7 mg) is negligible against a 300 mg dose.
- **FcεRI is a two-state receptor pool** (free and IgE-armed) with
  IgE-stabilised armed receptor (t½ 19 d) and fast turnover of unoccupied
  receptor (t½ 7 h). This reproduces the known 1–2 week lag between free-IgE
  suppression (hours) and FcεRI downregulation (days), which is what sets the
  onset of omalizumab's clinical effect.
- **Remibrutinib is modelled as covalent occupancy**, not concentration:
  occupancy accumulates with exposure and recovers only through BTK
  resynthesis (t½ 24 h), which is why a drug with a 1.4 h plasma half-life
  sustains an effect.
- **35 % of mast-cell activation is IgE-independent** (`f_ind`), standing for
  MRGPRX2, complement and type IIb autoantibody signalling. This is what stops
  anti-IgE therapy from curing every simulated patient, and it is exposed as a
  dashboard slider.
- **ISS is the itch score and HSS the hive score**, following the pivotal
  trials. (An earlier draft of this rebuild had them reversed; the mechanistic
  map caught it.)
- **The placebo arm is explicit.** Scenarios 2–8 run a 4-week antihistamine
  lead-in, so t = 0 is the randomisation visit at UAS7 ≈ 31 — the entry
  severity of ASTERIA, GLACIAL, CUPID and REMIX — and the spontaneous-remission
  drive starts decaying at that point, which is exactly what the placebo arms
  of those trials measure.

---

## 4. 검증 결과 (checks)

42 checks, all passing. Full output in `csu_reference_output.txt`.

### Structure
| Check | Result |
|---|---|
| Model compiles | PASS |
| Compartment count ≥ 15 | 30 |
| Untreated state stationary over 52 weeks | worst relative drift 2.1 × 10⁻¹¹ |
| IgE pool mass balance d(free+complex)/dt = in − out | residual 6.7 × 10⁻⁴ (first order in step size) |
| FcεRI synthesis balances degradation at baseline | exact |
| No state negative in any scenario | min −1.4 × 10⁻⁹ (solver round-off) |
| ISS, HSS within 0–3; UAS7 within 0–42; BTK occupancy within 0–1 | PASS |

### Every drug does something
This is the check v1 would have failed. Each arm must move UAS7 by ≥ 1 point
against antihistamine alone at week 12:

| Arm | ΔUAS7 vs antihistamine alone |
|---|---|
| Updosed antihistamine | −4.3 |
| Omalizumab 150 mg q4w | −12.1 |
| Omalizumab 300 mg q4w | −12.9 |
| Dupilumab 300 mg q2w | −8.5 |
| Remibrutinib 25 mg BID | −11.8 |
| Ciclosporin 100 mg BID | −9.6 |

Mechanistic consequences also checked: omalizumab suppresses free IgE 93.7 %,
raises total IgE 3.1-fold, downregulates FcεRI to 13.6 % of baseline, and
reverses basopenia (33 % → 64 % of the healthy count); remibrutinib reaches
0.83 BTK occupancy.

### PK
| Quantity | Model | Literature |
|---|---|---|
| Cetirizine 10 mg Cmax | 0.259 mg/L | ~0.3 mg/L |
| Cetirizine t½ | 6.4 h | 6–10 h |
| Omalizumab 300 mg q4w Css | 36.9 mg/L | 25–45 mg/L |
| Omalizumab terminal t½ | 29.5 d | 24–26 d |
| Dupilumab 300 mg q2w Css | 58.3 mg/L | 60–80 mg/L |
| Omalizumab dose proportionality | 2.000 | linear PK by construction |

### Behaviour
- UAS7 falls monotonically with omalizumab dose: 11.3 > 10.0 > 9.3 > 8.9 for
  75 / 150 / 300 / 600 mg.
- Withdrawal at week 24 relapses (UAS7 7.9 → 12.9 by week 56) and free IgE
  returns to the untreated trajectory (71.1 vs 74.8 IU/mL).

### Calibration against the pivotal trials
| Arm | Week | Target UAS7 | Model | Deviation | Source |
|---|---|---|---|---|---|
| Antihistamine (trial placebo) | 0 | 31.0 | 31.2 | +0.2 | ASTERIA/GLACIAL/CUPID/REMIX entry |
| Antihistamine (trial placebo) | 12 | 23.0 | 22.2 | −0.8 | ASTERIA II, PMID 23432142 |
| Omalizumab 300 mg q4w | 12 | 9.3 | 9.3 | 0.0 | ASTERIA II (−21.7) |
| Omalizumab 300 mg q4w | 24 | 8.0 | 7.9 | −0.1 | GLACIAL 23810097 / ASTERIA I 25046337 |
| Dupilumab 300 mg q2w | 24 | 10.5 | 11.4 | +0.9 | CUPID A, PMID 38431226 (−20.5) |
| Remibrutinib 25 mg BID | 12 | 10.5 | 10.4 | −0.1 | REMIX-1/2, PMID 40043237 (−20.0) |
| Ciclosporin | 12 | 12.0 | 12.6 | +0.6 | PMID 28916431 |

### 재현하지 못한 표적 (the held-out miss)

**Omalizumab 150 mg q4w, week 12: target UAS7 16.4 (ASTERIA II, ΔUAS7 −14.6);
model 10.0.** The model makes 150 mg almost as good as 300 mg and is wrong by
6.4 points.

This is structural, not a tuning failure. With linear omalizumab PK, doubling
the dose doubles the concentration, and free IgE is already 89 % suppressed at
150 mg — so the armed-receptor pool, and therefore the clinical effect,
saturates. A parameter sweep over the binding constant confirms the trade-off:
raising `KD_OMA` from 3 to 30 nM does separate the arms (UAS7 15.8 vs 12.8) but
only by making free-IgE suppression at 300 mg fall to 63 %, contradicting the
measured 90–95 %. The two observations cannot both be satisfied by a
mean-patient model. The clinical 150-vs-300 gap is a *responder-fraction*
effect driven by baseline-IgE heterogeneity, and reproducing it requires a
population model with inter-individual variability on `IgE0` and `f_ind`. The
150 mg arm is kept in the model and the miss is recorded rather than hidden.

---

## 5. Shiny 앱 (dashboard)

Rebuilt. The app now reads the model code out of `csu_mrgsolve_model.R`, so the
dashboard and the model script cannot diverge again.

- All 27 outputs render under `shiny::testServer` across three parameter sets
  (including an anti-IgE non-responder phenotype with `f_ind` = 0.65 and an
  untreated low-severity patient).
- The app was launched on 127.0.0.1:7788 and all 8 tabs were opened in headless
  Chromium: 17 plots drew, every table populated, **zero console errors**.
- Tabs: patient profile · drug PK · IgE & mast cells · cytokine network ·
  clinical endpoints · scenario comparison · biomarkers · model & references.

## 6. 기계론적 지도 (mechanistic map)

163 nodes, 9 clusters — kept. Corrections made:

- 11 drug-mechanism edges converted to `arrowhead=tee`, so inhibition is no
  longer drawn as an activating arrow with a "↓" in the label.
- `Omalizumab_IgE → IgE_free` reversed: free IgE forms the complex, not the
  other way round.
- Stale parameter labels corrected to the v2 values (omalizumab ka 0.011/h,
  Kd 3 nM; cetirizine Emax/EC50; BTK occupancy 0.83).
- The BTK-inhibitor nodes now name remibrutinib and its covalent mechanism.
- Re-rendered to SVG and 150 dpi PNG.

The map also found a bug: its (correct) ISS7/HSS7 node labels disagreed with
the rebuilt model, which had the two scores reversed. The model was fixed.

## 7. 참고문헌 (references)

**v1: 0 of 45 PMIDs verifiable.** After fixing the validator (see below),
34 of 45 PMIDs belonged to an unrelated paper — "Urinary diversion and bladder
substitution in patients with bladder cancer" for a chronic-urticaria
diagnostic consensus, "Growth response of soda lake bacterial communities to
simulated rainfall" for an anti-IgE PK/PD model, and so on. Many were one or
two digits away from the correct PMID (21532758 for 21532759; 23115724 for
23115729; 29452207 for 29208545), the signature of fabricated identifiers.

The file was rebuilt from PubMed records: 60 references in 13 sections, each
citation (authors, title, journal, year, volume, pages) written from the
E-utilities summary of the PMID it links to. **60/60 verified.**

### 검증 스크립트 수정 (validator fix)

`scripts/validate_refs.py` reported 0/45 on this file even for correct PMIDs.
The parser prefers a `**bold**` chunk as the title, which holds for most of the
library — but this file bolded the *author list*, so every reference was scored
by comparing an author list against a PubMed title. Added `_looks_like_authors()`,
which rejects a bolded chunk that ends in "et al." or reads as a run of
"Surname AB" initial-groups. This is the third parser defect found by a
validation session (after the "et al." sentence split in the
chronic-pyelonephritis and CTEPH runs) and it affects every reference file
written in that style.

---

*교육·연구 목적의 QSP 모델입니다. 임상 의사결정에 사용할 수 없습니다.*
