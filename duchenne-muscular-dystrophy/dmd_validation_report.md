# Duchenne Muscular Dystrophy (DMD) — Validation Report

| | |
|---|---|
| Model | `duchenne-muscular-dystrophy/` (abbr `dmd`) |
| Validated | 2026-12-18 |
| Validator | Claude Code scheduled routine · `claude-opus-5-5` (Claude Opus 5.5) |
| Version before | v1.0 (22 ODE compartments — the README claimed 19 — 6 scenarios, time in hours; did not compile) |
| Version after | **v2.0** rebuild: 29 ODE compartments on an age axis, 12 named regimens, 9 drugs |
| Verdict | **FAIL → PASS (one documented miss).** v1.0 could not be compiled by mrgsolve for three independent reasons. Once forcibly patched it diverged: membrane integrity, a quantity defined on 0–1, reached −1.1×10¹¹ within 13 simulated days and the solver aborted at t = 408 h, 0.8 % of the way through its own 6-year horizon. v2.0 passes **72 of 73** calibration checks, 46 of which are independent of fitting (45 pass). The single failure is the idebenone respiratory effect, explained in §5.4. All **61** PubMed references now verify, **96/96** Shiny outputs render in `testServer` across four input states, and all **8** tabs render in headless Chromium with 0 output errors and 0 JavaScript errors. |
| Environment | R 4.3.3, mrgsolve 2.0.1, shiny 1.16.1, DT 0.34.0, ggplot2, dplyr, tidyr, Graphviz 2.43, Chromium via Playwright |
| Reproduce | `Rscript dmd_calibration_checks.R` (≈70 s) · `Rscript dmd_shiny_test.R` · `Rscript dmd_mrgsolve_model.R` · `python3 -I ../scripts/validate_refs.py dmd_references.md` |

---

## 1. What was wrong with v1.0

### 1.1 It never compiled — three separate blockers

`Rscript dmd_mrgsolve_model.R` on v1.0 fails before a single ODE is evaluated.

| # | Blocker | mrgsolve error |
|---|---|---|
| 1 | The model declared all 22 compartments **twice**: once in `$CMT @annotated` and again in a `$INIT` block. | `Duplicated model names: DEPOT_CS CENT_CS PERIPH_CS … LVEF_pct` |
| 2 | `$CAPTURE` listed 14 names that are compartments (`DYS TGFb FIB SC M1 M2 MEMI CAI ROS NFkB SWD FVC_pct LVEF_pct MF`). | `compartment should not be in $CAPTURE` |
| 3 | After fixing 1 and 2, the C++ translation unit will not build: the parameters `TGFb_0`, `FIB_0`, `SC_0`, `MF_0`, `SWD_0`, `M1_0`, `M2_0` collide with the `<CMT>_0` initial-condition aliases mrgsolve generates for the compartments of the same name. | `conflicting declaration 'const double& FIB_0'`, ×7 |

The Shiny app carried its own second copy of the model with the same `$CAPTURE` collision, so it could not start either. **This model had never been run.**

### 1.2 Patched, it was not a disease model

With the three blockers repaired and *nothing else changed*, the untreated natural-history scenario — the model's own scenario 1 — behaves as follows:

| Simulated time | MEMI (defined 0–1) | CAI (normal = 1) | ROS | Satellite cells (%) | Fibrosis (max 100) | Serum CK |
|---|---|---|---|---|---|---|
| 100 h (4 d) | **−8.8 × 10⁵** | 5.1 × 10⁵ | 1.8 × 10⁵ | 1 × 10⁻⁸⁴ | 100 (pinned) | **−0.004 U/L** |
| 200 h | −6.2 × 10⁸ | 2.2 × 10⁸ | 7.9 × 10⁷ | 0 | 100 | negative |
| 320 h | **−1.1 × 10¹¹** | 2.7 × 10¹⁰ | 9.8 × 10⁹ | 0 | 100 | negative |
| 408 h | lsoda aborts: `repeated error test failures`, `istate = -4` | | | | | |

The cause is in the membrane equation itself. Without steroid,

```
dxdt_MEMI = KR_MEM*DYS_EFF*(1-MEMI)*SC_EFF - KD_MEM*(1-DYS_EFF)*CAI
```

and since DMD dystrophin gives `DYS_EFF ≈ 4×10⁻⁴`, the first term vanishes and the second is an unopposed −0.15·CAI. MEMI has no floor, so it goes negative; `CA_INFLUX = CA_IN*(1-MEMI)*KMEM_CA` then grows without bound, which raises CAI, which raises ROS, which raises MEMI's loss term. The blow-up is structural, not numerical.

### 1.3 Further defects found in the patched model

| Defect | Evidence |
|---|---|
| **Nothing was at a steady state.** The `$INIT` block asserted a "DMD baseline" (CAI 2.5, ROS 3.0, NF-κB 3.5, M1 15, M2 8, TGF-β 12) that is not a fixed point of the equations it was given to. Solving the ODEs at those parameters gives CAI 1.37, ROS 1.39, NF-κB 3.02, M1 3.4, M2 3.4, TGF-β 4.5. Every state jumped on the first step. | hand-solved from the v1 rate constants |
| **Gene therapy produced 2,600 % dystrophin.** `DYS_from_AAV = EFF_AAV*AAV_MUS*1e-12*1e3` with the label dose 1.33×10¹⁴ vg/kg gives ≈2.6×10³ % of normal. The parameter `DYS_MAX : 30` ("max achievable dystrophin with gene therapy") was declared and never used. | `$MAIN` of v1 |
| **The dystrophin compartment was a no-op.** `dxdt_DYS = KEXP_DYS*(DYS_TOTAL > 0 ? 0.0 : 0.0) - KDEC_DYS*DYS` — the production term is literally zero either way, so `DYS` could only decay. | `$ODE` of v1 |
| **The steroid term had a sign error that made it a constant growth term.** `- KD_CS_MEM*C_CS*MEMI*(-1.0) + KD_CS_MEM*C_CS*(1-MEMI)` sums to `+KD_CS_MEM*C_CS`, i.e. +0.4 h⁻¹ at the deflazacort steady state, independent of MEMI. Membrane integrity grows past 1 without limit and `CK_serum = 20000*(1-MEMI)*…` goes negative. | `$ODE` of v1 |
| **Endpoints were their own ODEs with hand-set decline rates, and the rates were wrong by ~50×.** `dxdt_SWD = -KSWMD_DC*(1+(1-DYS_EFF)*2)*SWD` gives −1.8×10⁻⁴ h⁻¹, i.e. 6MWD 380 → 79 m in one year. The header claims calibration to "−6 m/yr". FVC fell 95 → 67 %/y against a claimed 4 %/y. | `$ODE` of v1 |
| **Bioavailability was declared and never used.** `F_CS : 0.72` appears in `$PARAM` but the dose enters `DEPOT_CS` at full amount. Scenario 3 (prednisone) differs from scenario 2 only by `param(F_CS = 0.82)`, which therefore changes nothing: the two steroid arms differed solely in mg. | v1 scenario code |
| **The Shiny app ran a different model.** The app's embedded copy set `dxdt_DYS = 0.0` and omitted AAV from `DYS_TOTAL` entirely, so the gene-therapy controls moved vector into muscle and produced **no dystrophin at all**. | `CODE_DMD` in the v1 app |
| **ASO clearance was off by 3.4×.** `dxdt_CENT_ASO = -(CL_ASO/1000)*CENT_ASO` treats `CL/1000` as a rate constant; the rate constant is `CL/V1 = 339/290 = 1.17 h⁻¹`, not 0.21 h⁻¹. | `$ODE` of v1 |
| **35 of 57 references were wrong.** PMIDs pointed to a forensic-DNA data-bank paper, a yeast-chromatin Bayesian analysis, a paper on acoustic waves in the human skull, a rotavirus genome from Nigeria, and others. Three entries (the DMD QSP/modelling section) cited papers that do not exist, with invented authors, journals and volumes. A recurring set of invented surnames had been spliced into 13 otherwise real author lists. | `scripts/validate_refs.py` |
| **The map drew every inhibition as an activation.** The `.dot` file used `arrowhead=tee` exactly 0 times. 35 edges are inhibitory in their own labels — "Inhibits", "Represses utrophin", "Suppresses", "Antagonizes", "Blocks ActRIIB signaling", "Antioxidant scavenging", "↓ Fat infiltration", "↓ BMD" — and all were drawn as ordinary arrows. | `dmd_qsp_model.dot` |
| **The README over-counted and mis-counted the map.** It claimed "186+ nodes, 12 clusters"; the file has 212 nodes and 13 `subgraph cluster` blocks. | `README.md` |

---

## 2. v2.0 design

29 ODE states, 110 parameters, time in hours but simulated and reported on an **age axis** (default age 2 → 25 years).

| Layer | States | Content |
|---|---|---|
| Glucocorticoid PK | `GC_D`, `GC_C`, `GC_P`, `GC_B` | One two-compartment oral engine in prednisolone-equivalent units, with drug-specific `KA/F/CL/V/Q/POT/SE/WG` for prednisone, deflazacort and vamorolone. `GC_B` is a receptor-transduction biophase (t½ 20 h) that turns the daily oral spike into the smooth signal the PD actually responds to. |
| PMO PK | `ASO_C`, `ASO_P`, `ASO_M` | Two-compartment IV with the Exondys 51 label values (CL 339 mL/h/kg, Vss 600 mL/kg); `ASO_M` is the myonuclear pool driven by tissue exposure per kg so mg/kg dosing is weight-independent. |
| Gene therapy | `AAV_C`, `AAV_M` | Transduction competes with non-productive clearance; the resident genome is lost slowly (t½ ≈ 7 y) as the child grows. |
| Add-ons | `GIV_D`, `GIV_C`, `IDB_D`, `IDB_C` | Givinostat BID oral, idebenone TID oral. |
| Dystrophin | `DYS_S`, `DYS_M` | Exon-skipped and micro-dystrophin, each turning over with the ~30 d dystrophin protein half-life. Micro-dystrophin is weighted by `MICRO_POT = 0.25` because it lacks most of the central rod domain. |
| Damage cascade | `CAI`, `ROS`, `NFKB`, `M1`, `M2`, `TGFB` | Each normalised so a healthy boy sits at exactly 1.0. |
| Tissue replacement | `FIB`, `FAT`, `SC` | Fibrogenesis and FAP adipogenesis saturate at the free cross-section and are amplified by failed regeneration (`1 + KFIB_SC·(1−SC)`); resolution requires both an intact satellite-cell pool and dystrophin, so it switches off as DMD progresses. |
| Muscle mass | `MUSL`, `MUSR`, `MUSH` | Limb, respiratory and cardiac, each a regeneration-minus-necrosis balance against a ceiling of `1 − FIB − FAT`. Diaphragm and myocardium are spared until limb fibro-fatty excess passes `FFL_RESP = 0.36` / `FFL_CARD = 0.30`, which is why FVC%p and LVEF stay normal through the first decade and then fall steeply. |
| Treatment burden | `GCAUC`, `BWX` | Cumulative systemic side-effect burden, and glucocorticoid-induced excess body weight. |

**Three structural rules that v1.0 broke and v2.0 enforces.**

1. **The healthy boy is an exact fixed point.** With dystrophin at 100 % of normal, the maximum relative drift of the 12 disease states over 20 simulated years is **4.0 × 10⁻⁴**. The default initial conditions are computed in `$MAIN` from the rate constants (e.g. `MUSL_0 = (1 − FIB_HLTH − FAT_HLTH)·KREG/(KREG + KNEC·NEC_BAS)`), not typed in.
2. **No endpoint is its own ODE.** 6MWD, NSAA, 4-stair climb, time-to-stand, FVC%p, PEF%p, LVEF and CK are all algebraic read-outs of `MUSL`/`MUSR`/`MUSH` in `$TABLE`. A drug cannot move an endpoint without moving muscle.
3. **Every fraction is bounded by construction.** Production terms carry `(1 − x)`, loss terms carry `x`. Checks S2.* confirm every fraction stays inside [0, 1] over the whole untreated run.

**Why deflazacort beats prednisone.** At 0.9 vs 0.75 mg/kg/d the two give near-identical receptor occupancy (0.65 vs 0.61), so an exposure argument cannot produce the CINRG difference. v2.0 routes it through a mechanism instead: prednisone causes far more weight gain (`WG_GC` 1.00 vs 0.35), excess weight enters body weight, body weight drives the mechanical-overload term, and overload drives the necrosis flux. The model reproduces +10.6 kg of prednisone-attributable weight at age 15 against +3.9 kg on deflazacort, and the **direction** of the LoA difference (13.79 vs 13.31 y). The published gap is larger (≈1.1–2.1 y) than the model's 0.5 y; this is recorded as a partial reproduction, not a match.

---

## 3. Calibration — computed in R (`Rscript dmd_calibration_checks.R`)

All 73 rows are in `dmd_calibration_results.csv`. **72 pass. Of the 46 checks that were not used to fit anything, 45 pass.**

| Domain | Checks | Pass |
|---|---|---|
| Structure / self-consistency | 8 | 8 |
| Healthy reference boy | 6 | 6 |
| Untreated natural history | 12 | 12 |
| Becker-range genotype | 2 | 2 |
| Pharmacokinetics | 6 | 6 |
| Dystrophin restoration | 7 | 7 |
| Glucocorticoid efficacy | 17 | 17 |
| Add-on therapies | 7 | 6 |
| Mechanism | 8 | 8 |

### 3.1 Natural history and glucocorticoids

| Source | Endpoint | Published | Model | Use |
|---|---|---|---|---|
| McDonald 2018 Lancet (CINRG DNHS) | median age at LoA, no glucocorticoid | 10.0 y | 10.30 y | fit |
| McDonald 2018 | median age at LoA, daily deflazacort | 14.5 y | 13.79 y | fit |
| Bello 2015 / McDonald 2018 | median age at LoA, daily prednisone | 12.4–13.9 y | 13.31 y | **indep** |
| Escolar 2011 (CINRG) | daily beats 10-on/10-off intermittent | daily better | +1.72 y | **indep** |
| Merlini 2012 / Bushby 2010 | starting at 8 rather than 5 costs ambulation | earlier | −2.15 y | **indep** |
| McDonald 2013 Muscle Nerve | 6MWD at age 7 on daily GC | ~360–400 m | 376 m | **indep** |
| Mazzone 2011 / Ricotti 2016 | 6MWD slope age 7–10 on daily GC | −20 to −45 m/y | −40.5 m/y | **indep** |
| Ricotti 2016 | NSAA slope age 7–12 on daily GC | −1.5 to −3.5 /y | −2.57 /y | **indep** |
| Zatz 1991 / Rodillo 1989 | serum CK age 4, untreated | 15,000–35,000 U/L | 22,950 U/L | fit |
| Zatz 1991 | CK(14)/CK(4) — CK falls as muscle is lost | < 0.4 | 0.07 | **indep** |
| Griggs 1991 / Mendell 1989 | CK falls within weeks of starting a GC | ratio 0.3–0.6 | 0.46 | fit |
| Desguerre 2009 | endomysial fibrosis, biopsy age 5–7 | 15–30 % | 17.7 % | fit |
| Willcocks 2016 | MRI vastus lateralis fat fraction, age 7 | ~10–20 % | 22.7 % | fit |
| Barnard 2018 | MRI thigh fat fraction, age 10 / 12 | ~30–45 / ~45–60 % | 35.2 / 41.9 % | **indep** |
| Nigro 1990 | age LVEF first < 55 %, untreated | ~10 y | 10.2 y | **indep** |
| Schram 2013 JACC | GC delays LVEF < 55 % | several years | +5.89 y | **indep** |
| Phillips 2001 / Rideau 1981 | age FVC < 30 % predicted, untreated | mid–late teens | 14.9 y | **indep** |
| Birnkrant 2018 | FVC % predicted at 12 on daily GC | ~85–95 | 86.8 | **indep** |
| Bello 2015 | prednisone-attributable excess weight at 15 | ~8–12 kg | 10.6 kg | fit |
| Bello 2015 | deflazacort causes less weight gain | much less | 6.7 kg less | fit |
| Guglieri 2022 (VBP15-004) | vamorolone 6 mg/kg/d non-inferior to prednisone | non-inferior | ΔLoA 0.11 y | fit |
| Hoffman 2019 / Mah 2022 | vamorolone preserves growth | ~0 excess kg | +0.2 kg | **indep** |

### 3.2 Pharmacokinetics

| Source | Endpoint | Published | Model | Use |
|---|---|---|---|---|
| Pickup 1979 / Rohatagi 1997 | prednisolone Cmax after 0.75 mg/kg in a ~22 kg boy | 300–900 ng/mL | 686 ng/mL | **indep** |
| Pickup 1979 | prednisolone Tmax / apparent t½ | 1–2 h / 2–4 h | 1.0 h / 2.5 h | **indep** |
| Exondys 51 US label | eteplirsen Cmax after 30 mg/kg IV | ~100–130 µg/mL | 90 µg/mL | fit |
| Exondys 51 US label | eteplirsen terminal t½ | 3–4 h | 3.4 h | fit |
| Duvyzat label / Bettica 2016 | givinostat Cmax at the 53 mg BID band | ~100–300 ng/mL | 247 ng/mL | **indep** |

### 3.3 Dystrophin restoration — the sharpest test of the drug layer

Each row is the dystrophin percentage the model reaches on the label regimen at the week the trial measured it. These four PMO efficiencies and the one vector efficiency are the only parameters fitted here; the *ordering* and the gene-therapy durability are predictions.

| Source | Drug and regimen | Published | Model |
|---|---|---|---|
| Mendell 2016 Ann Neurol | eteplirsen 30 mg/kg/wk, week 180 | 0.93 % | 0.98 % |
| Frank 2020 Neurology | golodirsen 30 mg/kg/wk, week 48 | 1.02 % | 1.07 % |
| Wagner 2021 / ESSENCE | casimersen 30 mg/kg/wk, week 48 | 1.74 % | 1.79 % |
| Clemens 2020 JAMA Neurol | viltolarsen 80 mg/kg/wk, week 25 | 5.9 % | 5.94 % |
| Mendell 2023 EMBARK | delandistrogene moxeparvovec 1.33×10¹⁴ vg/kg, week 12 | 34 % | 33.4 % |
| Mendell 2020 JAMA Neurol | micro-dystrophin persists at 5 years | persistent | 21.2 % | 

A consequence the model was not fitted to: at 0.98 % dystrophin the sarcolemmal-protection function returns 0.012, so **adding eteplirsen to deflazacort moves loss of ambulation by +0.18 y** — the model independently reproduces the clinical observation that exon 51 skipping at this exposure is close to inert.

---

## 4. Mechanism checks

| Source | Quantity in untreated DMD muscle | Published | Model |
|---|---|---|---|
| Mallouk 2000 / Bodensteiner 1978 | cytosolic calcium | ~2–3 × normal | 2.62 × |
| Rodriguez 2003 / Kim 2013 | oxidative-stress markers | ~2–3 × | 2.33 × |
| Monici 2003 Neurology | NF-κB activity | ~2–3 × | 2.20 × |
| Bernasconi 1995 J Clin Invest | active TGF-β1 | ~2–4 × | 2.20 × |
| Blau 1983 / Heslop 2000 | satellite-cell pool by age 11 | depleted | 0.19 of normal |

Plus four internal checks: glucocorticoid reduces the necrosis flux; mechanical overload rises 3.0-fold between age 3 and 10 as muscle is lost; no combination of therapies can push an endpoint above the healthy reference; and 25 % dystrophin (Becker range) keeps the patient ambulant past 20.

---

## 5. What the model gets wrong — recorded, not hidden

### 5.1 Idebenone respiratory effect (the one failing check, T6)
DELOS reported a 52-week PEF%p change of −9.0 on placebo and −3.05 on idebenone. The model reproduces the placebo arm almost exactly (−9.28) but gives only −7.50 on idebenone, against a pass window of −5 to −1. Idebenone's plasma half-life is ~1 h, so three daily doses give a spiky profile whose time-averaged target occupancy is low; the model's single plasma-driven ROS effect cannot deliver DELOS's benefit without a tissue-retention compartment the PK data do not support. The check is left failing rather than widened.

### 5.2 Deflazacort-vs-prednisone magnitude
Reproduced in direction (deflazacort later LoA) and in its mechanism (weight gain → mechanical load), but the model's 0.48 y gap is smaller than the published 1.1–2.1 y.

### 5.3 Givinostat and EMBARK, in opposite directions
EPIDYS reported a 4-stair-climb difference of 1.25 s at 72 weeks; the model gives 0.35 s — a real effect, under-predicted. EMBARK reported an NSAA treatment effect of +0.65 points at 52 weeks (not significant); the model gives +1.29, roughly twofold **over**-predicted. Both pass their (wide) windows but neither is a match, and they err in opposite directions, so there is no single scaling that fixes both.

### 5.4 Other limitations
- Untreated respiratory decline is steeper than the sparse pre-steroid literature suggests (FVC%p 66 at age 10 against an expected ~80).
- NSAA peaks at 23.2 on deflazacort against a published ~25–27.
- There is no virtual population: every run is a single deterministic patient. Genotype enters only through the `DYS_GENO` dystrophin percentage, not through specific exon deletions, and the exon-51/53/45 eligibility fractions are not modelled.
- Ataluren, pamrevlumab, losartan and myostatin inhibitors appear on the mechanistic map but have no PK/PD in the ODE model.
- `BWX` feeds body weight for the mechanical-load and PK-scaling terms, but the precomputed dose records use nominal weight, as real weight-band dosing does.

---

## 6. Other deliverables

**References** — rebuilt from 57 to **61**, every one verified against the live PubMed record (`61/61`, validator exit 0). Besides 22 transposed-digit PMIDs, nine entries cited papers that do not exist and were replaced with the real work: the CINRG DNHS steroid-regimen paper (Bello 2015, PMID 26311750), the vamorolone VISION-DMD trial (Guglieri 2022, PMID 36036925), the casimersen dose-titration trial (Wagner 2021, PMID 34105177), and four real DMD pharmacometrics papers in place of three invented ones.

**Mechanistic map** — 213 nodes, 12 clusters, 257 edges. 35 inhibitory edges now carry `arrowhead=tee`; previously the file used it zero times. A legend was added explaining the edge semantics (as an HTML-label node, because the graph uses `splines=ortho`, whose router aborts on a disconnected cluster). SVG and 150-dpi PNG re-rendered.

**Shiny app** — rewritten from scratch. It now `source()`s `dmd_mrgsolve_model.R` instead of carrying a second, divergent copy, so the dashboard and the calibration suite are the same model. 8 tabs. `dmd_shiny_test.R` forces all 24 outputs under 4 input states: **96/96 render**. In headless Chromium all 8 tabs render with **0 output errors and 0 JavaScript errors**, including the 12-scenario comparison.

---

*Validation performed 2026-12-18 by the Claude Code scheduled routine. Model files: `dmd_mrgsolve_model.R`, `dmd_calibration_checks.R`, `dmd_calibration_results.csv`, `dmd_shiny_app.R`, `dmd_shiny_test.R`, `dmd_qsp_model.dot/.svg/.png`, `dmd_references.md`.*
