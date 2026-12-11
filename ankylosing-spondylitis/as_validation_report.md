# Ankylosing Spondylitis (AS) QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (22 "compartments", hours, did not compile) → **v2** (33 ODE compartments, days, rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 did not compile, and once patched it had no steady state: every arm, placebo included, drove CRP from 15 to ~860 mg/L and pinned BASDAI at 10, so all arms had the same 2 % ASAS20. v2 passes **40/42** checks: all 5 structural, all 9 PK and 26/28 clinical. The Shiny app renders **39/39** outputs over three input sets, and all 7 tabs open in Chromium with no errors. **77/77** references verify against PubMed; 37 of the 56 v1 PMIDs were wrong. |

## 1. What was checked in v1

| Area | Finding |
|------|---------|
| Code | **Did not compile.** Compartments were declared in both `$CMT` and `$INIT` ("duplicated model names"), and compartments were listed in `$CAPTURE`. Once that was patched, the placebo scenario crashed (`param(list())`). The Shiny app embedded its own abbreviated copy of the same model. |
| Units | Concentrations were computed as `amount / V(mL) × 1e6` and labelled µg/mL. Adalimumab reached 5 000 "µg/mL" and tofacitinib 1.6 × 10⁶ "ng/mL", so every Emax term was saturated. |
| Oral PK | Tofacitinib, upadacitinib and naproxen had a constant zero-order input (`ka × dose × F`) in `$ODE` that was **on in every arm**, plus bolus doses straight into the central compartment. |
| Steady state | Production `kprod × base` against degradation `kdeg × X` gave a TNF fixed point of ~330 pg/mL against an initial 18. Untreated over 52 weeks: TNF 18 → 372 pg/mL, IL-17A 35 → 1 568, CRP 15 → 862 mg/L. The disease-activity index was initialised at 0.68 but normalised to ~0.33. |
| Endpoints | BASDAI was clipped at 10 in every arm by week 12, so ASAS20 was 2.1 % in every arm. ASAS20 was a logistic function of mean BASDAI with no placebo arm. mSASSS rose 54 units/yr (literature ~1). |
| Mechanism | TNF inhibition increased bone formation through a hard-coded "DKK1" term but decreased mSASSS through another term with the opposite sign. There was no IL-23-independent IL-17 source, so the model could not explain why IL-23 blockade fails. |
| Map | 190 nodes, 10 clusters. 17 inhibitory edges were drawn with normal arrowheads (no tee), and the PK edge labels carried v1's wrong unit-converted values (e.g. adalimumab ka 0.019/h, V 7.6 L). |
| References | 19/56 PMIDs correct. 26 pointed to unrelated papers (off by a few digits) and 11 were fabricated or misattributed. |

## 2. What v2 changed

| Item | v2 |
|---|---|
| Time and units | Days; mg and L, so concentrations are mg/L = µg/mL (ng/mL for the oral small molecules). |
| PK | Adalimumab (label: trough 4.7 µg/mL, t½ 14 d); etanercept (Cmax 2.3, Cmin 1.1 µg/mL); secukinumab 2-compartment from Bruin 2017 (trough 14.6, t½ 26 d); risankizumab; tofacitinib (t½ 3.2 h, Cmax 34 ng/mL); upadacitinib ER (AUC24 379 ng·h/mL); naproxen (Css 73 µg/mL). Every oral drug has a gut depot with `F_` bioavailability. |
| Immunology | IL-23 → Th17 (IL-23-dependent, 15 % of axial IL-17A) plus innate γδ T/ILC3/MAIT IL-17A (IL-23-independent); TNF fed partly by IL-17A; IL-6 from TNF and IL-17A; CRP with t½ 19 h (Vigushin 1993). The entheseal lesion is driven multiplicatively by TNF and IL-17A signal. |
| JAK inhibitors | JAK1 occupancy reaches IL-6 → CRP fully and IL-23R, innate-cell drive, TNF production and the lesion partially. |
| Symptoms | BASDAI-scale symptom state = non-inflammatory floor + inflammatory span × (lesion + PGE2), plus a separate placebo/context response. |
| Virtual trials | Patient-level variability plus the four ASAS domains with per-patient scaling and visit noise; ASAS20/40, BASDAI50 and ASDAS-CRP are computed with the published rules. |
| Bone | Lesion memory (τ 1.5 y) → fat metaplasia (τ 2 y) → ossification under Wnt (DKK1 brake, PGE2-EP4) → mSASSS; RANKL → osteoclasts → lumbar BMD. |
| Steady state | Closed-form untreated steady state for any patient; `SSINIT = 0` lets the user set `init()` without `$MAIN` overriding it. |
| Code layout | Pure mrgsolve spec + `as_sim.R` helpers + `as_validation.R` suite; the Shiny app sources the same files (no inline copy). |
| Shiny | Rewritten, 7 tabs. `shiny::req` is called explicitly because mrgsolve also exports `req()`. |
| Map | Tee arrowheads on all 17 inhibitory edges, PK labels set to v2 values, risankizumab dose and null result, IL-23-independent IL-17 share, IL-6R "CRP only" note, and fat metaplasia and TNF-brake nodes. Re-rendered to SVG and 150 dpi PNG. |
| References | 56 → 77, all verified; Section 14 lists 31 ★ calibration and validation sources. |

## 3. Key v2 results (full table in `as_calibration.csv`)

| Check | Target | v2 | Role |
|---|---|---|---|
| untreated 10-y drift (D = 0.5, 1, 2.5) | < 1e-8 | ≤ 3e-14 | structure |
| adalimumab ASAS20 / BASDAI50 wk12 | 58.2 / 45.2 % (ATLAS) | 65.0 / 43.6 % | fitted |
| placebo ASAS20 wk12 / wk16 | 20.6-29 % | 28.6 / 27.0 % | fitted |
| etanercept ASAS20 wk12 | 59 % (Davis 2003) | 63.3 % | held out |
| secukinumab 150 mg ASAS20 wk16 | 61 % (MEASURE 2) | 65.0 % | fitted |
| adalimumab ASAS40 wk16 | 36 % (COAST-V reference arm) | 34.1 % | held out |
| tofacitinib ASAS20 / ASAS40 wk16 | 56.4 / 40.6 % | **69.4** / 34.9 % | held out |
| upadacitinib ASAS40 wk14 (Δ placebo) | 52 % (+26, 13-40) | 45.0 % (+36) | held out |
| risankizumab Δ ASAS40 wk12 | −2.5 (−21.8 to 17) | +1.4 | held out |
| IL-6R blockade Δ ASAS20 / CRP ratio | +9.8 n.s. / normalised | +0.0 / 0.18 | held out |
| NSAID Δ ASAS20 at 6 wk | ~25 (49 vs 24) | 34 | held out |
| untreated mSASSS / 2 y | 2.0 (OASIS) | 2.30 | fitted |
| TNFi/untreated mSASSS ratio, years 0-2 | no difference | 0.98 | held out |
| TNFi/untreated rate ratio, years 4-8 | OR 0.52 | 0.60 | fitted |
| secukinumab / NSAID 2-y mSASSS | 0.62 (n.s.) | 1.19 | held out (pass, wide band) |
| mSASSS per baseline ASDAS unit | 0.72 / 2 y | **0.16** | held out |

## 4. Known misses and limitations

1. **Tofacitinib ASAS20 too high** (69 vs 56 %), while ASAS40 is slightly low (35 vs 41 %). The model's ASAS20/ASAS40 gap is wider than in the trials for every drug: the four ASAS domains share one symptom driver, so modest improvements pass the 3-of-4 rule too easily. Adalimumab ASAS20 sits at the top of its band (65 vs 58 %) for the same reason.
2. **Structural progression barely depends on baseline ASDAS** (0.16 vs 0.72 mSASSS/2 y per unit, Ramiro 2014). In the virtual population most ASDAS variance comes from non-inflammatory symptoms and CRP responsiveness, not from the lesion drive. Ramiro's estimate is also longitudinal (time-varying ASDAS), which a single baseline regression cannot reproduce.
3. **Secukinumab vs NSAID 2-year mSASSS ratio 1.19**, against 0.62 in Braun 2019 (n.s., p = 0.19). The model treats continuous naproxen as slowing new bone formation through PGE2-EP4 (the Wanders 2005 hypothesis, which ENRADAS did not confirm), so its NSAID arm progresses slowly.
4. **Placebo ASAS40 low** (10 vs 12.5-18 %).
5. The TNF-brake and repair-tissue (fat metaplasia) mechanisms are hypotheses. Their time constants are set to reproduce Haroon 2013's delayed effect, not measured.
6. JAK-inhibitor potencies are model-scale plasma IC50s fitted to the trial responses, not in-vitro values.
7. The 2-year lumbar BMD gain on TNFi (+2.6 %) is checked only for direction (no calibration source).
8. Not modelled: anti-drug antibodies, extra-articular disease (uveitis, IBD), peripheral arthritis, bimekizumab and certolizumab (the latter two appear in the map only).

## 5. Reference status

`python3 scripts/validate_refs.py ankylosing-spondylitis/as_references.md` reports 77/77 verified. In v1, 37/56 were wrong: 26 real papers with the wrong PMID were corrected, and 11 fabricated or misattributed entries were replaced with genuine, on-topic papers. The list grew by 21 (calibration trials, PK and structural sources), among them BUILDER-1 (23765873), ALIGN (24550171) and Wanders 2005 (15934081).
