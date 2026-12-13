# Bartter & Gitelman Syndrome QSP model — validation report

| Item | Detail |
|------|--------|
| Validation dates | 2026-12-12 (references, defect analysis) and 2026-12-13 (model rebuild) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (38 ODEs) → **v2.0** (31 ODE states, time in days; rebuilt, not patched) |
| Verdict | **FAIL → PASS (v2), 76/78 checks.** v1 compiled but its healthy reference was not a steady state, chloride and bicarbonate were free states with no electroneutrality constraint, and two of its headline claims contradicted the trials it cited. v2 is an exact steady state by construction, reproduces the Blanchard 2015 crossover RCT, the Reinalter COX studies, the Colussi and Nozu diuretic challenges and the Peters/Walsh genotype series. The two remaining misses are recorded in §5. References 71/71 verified. Shiny app rewritten (9 tabs, 75/75 renders in `testServer`, all tabs opened in Chromium with no output errors). Map redrawn: 101 nodes, 11 clusters, 149 edges. |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source("bgs_mrgsolve_model.R")` | v1 compiled and ran. |
| ODEs | Healthy reference run for 600 days with no lesion and no drug | **v1 had no steady state.** ECF volume grew 12 → 519 L, serum K 4.2 → 60 mmol/L, bicarbonate 25 → −1.9 mmol/L and chloride 103 → 65. At t = 0, sodium excretion was 27 mmol/day against an intake of 150. Nothing restored sodium balance, and ECF chloride and bicarbonate were separate free states with no electroneutrality constraint. |
| Phenotypes | `bgs_vpop()`, 600-day burn-in per genotype | **Every genotype diverged.** In Gitelman, Bartter III/IV and EAST, K hit its 0.5 mmol/L floor, HCO3 reached ~20,000 mmol/L, Cl ~ −10⁷ and urine volume its 25 L/day cap. The "emergent phenotype" table in the v1 header is not what the code produces. |
| Pharmacology vs trials | Read against the abstracts of the cited trials | (1) v1 asserted COX inhibition is "nearly inert" in Gitelman. In the only RCT (Blanchard 2015, PMID 25012174, n = 30 crossover) indomethacin 75 mg was the **most** effective drug: ΔK +0.38 (95% CI 0.23–0.53) vs eplerenone +0.15 and amiloride +0.19, and it lowered eGFR and renin. (2) v1 gave Bartter III a large TAL lesion (FTAL 0.45); Nozu 2010 (PMID 20810575) found CLCNKB patients respond **normally** to furosemide and not to thiazide. (3) Drug PK was not weight scaled — adult clearances in 12 kg infant scenarios. (4) Eplerenone, the third arm of the trial, was absent. |
| References | Every PMID checked with `scripts/validate_refs.py` plus author/year/journal against esummary | v1: 35/71 correct; most wrong PMIDs were off by 1–3 digits, #55 cited a title that does not exist, #62 could not be found. **Fixed on 2026-12-12: 71/71 verified.** |
| Shiny | 5 input sets × 15 outputs in `testServer`, then the app launched and all 9 tabs opened in Chromium | v1 embedded its own copy of the non-steady-state model. v2 app sources the model file; 75/75 renders, 0 output errors in the browser (the single console 404 is the favicon). |
| Map | Checked against the v2 equations and redrawn | v1 showed v1 mechanisms (COX inert in Gitelman, free HCO3 state, 38 compartments). v2 map: **101 nodes, 11 clusters, 149 edges**; a script confirms all 31 `$CMT` states carry a double border and that no double-bordered node is anything but a state. |

---

## 2. Defects found in v1

1. The healthy reference state was not a steady state: sodium excretion did not equal intake at t = 0, there was no pressure natriuresis, and every genotype diverged within 600 days.
2. Chloride and bicarbonate were independent free states, so bicarbonate could and did go negative; chloride-depletion alkalosis was asserted rather than produced.
3. "COX inhibition is nearly inert in Gitelman" — contradicted by the only randomised trial, which v1 cited as support.
4. Bartter III modelled as a predominantly TAL lesion — contradicted by Nozu 2010 and by the Walsh 2018 phenotype (lowest K and Mg, highest HCO3, nephrocalcinosis in 1/17).
5. Drug PK not weight scaled; eplerenone missing.
6. 35/71 references wrong, one with a fabricated title.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Steady state | Every regulated modifier equals 1 at the reference; the four balance constants (collecting-duct Na `VMAXCD`, distal K secretion `KSEC0`, chloride avidity `CLAV0`, DCT Mg capacity `VMAXMG`) are **derived in `$MAIN`** from the reference state and the prescribed intakes. All derivatives are zero at t = 0 for any weight, GFR or diet. | — |
| Acid–base | `HCO3 = Na + K − Cl − anion gap`. Chloride avidity rises as serum chloride falls and with MR-driven distal H⁺/NH₄⁺ export; KCl corrects the alkalosis, KHCO₃ does not. | Galla 2000; Luke & Galla 2012 |
| Sodium / volume | Serum Na is osmoregulated at 140 mmol/L, so salt loss appears as volume contraction → renin. Pressure natriuresis on the proximal tubule; **saturable** ENaC reabsorption in the collecting duct. | Hallow 2017; Moss & Thomas 2014 |
| Macula densa | Senses NaCl through its own NKCC2: a TAL lesion blinds it directly, a DCT lesion only through volume contraction → angiotensin → proximal reabsorption. Urinary PGE2 9.5× in antenatal Bartter, 1.3× in Gitelman — yet indomethacin still raises K in Gitelman through renin withdrawal and a lower filtered load. | Schnermann 2008; Harris 1994; Reinalter 2002; Blanchard 2015 |
| Bartter III | FTAL 0.85 / FDCT 0.04: normal furosemide response, absent thiazide response, lowest K and Mg of all genotypes. | Nozu 2010; Walsh 2018 |
| Magnesium | Saturable DCT reabsorption scaling with DCT mass and TRPM6: a TAL lesion sends a huge load to a hypertrophied DCT (Mg near normal in antenatal Bartter), NCC loss atrophies it (Gitelman and Bartter III lowest). CaSR senses magnesium, so oral magnesium cannot simply accumulate. | Loffing 2004; Voets 2004; Peters 2002 |
| Calcium | Segmental mass balance with **saturable** TRPV5 reabsorption: this is what flips the sign of urinary calcium between TAL and DCT lesions. | Greger 1985; Nijenhuis 2005 |
| Potassium | Distal secretion from flow, MR activity, plasma K, dietary K load (new `KLOAD` state) and ROMK availability, with the magnesium block of ROMK released by hypomagnesaemia. | Palmer 2000; Wang 2009; Huang & Kuo 2007 |
| Drugs | Indomethacin, celecoxib, amiloride, **eplerenone**, spironolactone → canrenone, enalapril → enalaprilat, all weight scaled (CL ∝ BW^0.75, V ∝ BW). COX-1 inhibition drives a GI mucosal injury index, which is what separates indomethacin from the COX-2 selective arm. | Helleberg 1981; Davies 2000; Vidt 1981; Cook 2003; Overdiek 1987; Todd 1986 |
| Diet | `bgs_diet(BW)` scales intake with weight. An adult diet with an infant's GFR made the derived magnesium capacity negative — found and fixed during this rebuild. | — |
| Diagnostics | Thiazide and furosemide challenges as 3-hour runs reporting the maximal rise in fractional chloride excretion. | Colussi 2007; Nozu 2010 |

## 4. Key v2 results (full table: `bgs_calibration.csv`)

### Untreated steady state (adult 60 kg, GFR 100)

| Genotype | K | Mg | HCO3 | uCa/Cr | uPGE2 | PRA | Urine (L/d) | eGFR |
|---|---|---|---|---|---|---|---|---|
| Healthy | 4.20 | 0.85 | 25.0 | 0.35 | 1.0 | 1.0 | 2.0 | 100 |
| Bartter I (SLC12A1) | 2.67 | 0.68 | 31.4 | 0.91 | 9.5 | 11.8 | 8.9 | 153 |
| Bartter II (KCNJ1) | 3.13 | 0.87 | 31.8 | 2.74 | 8.6 | 6.6 | 8.9 | 137 |
| Bartter III (CLCNKB) | 2.34 | 0.34 | 29.3 | 0.07 | 1.7 | 2.4 | 1.9 | 91 |
| Bartter IV (BSND) | 1.79 | 0.42 | 29.7 | 0.13 | 9.5 | 15.0 | 7.7 | 143 |
| Gitelman (SLC12A3) | 2.89 | 0.54 | 29.1 | 0.08 | 1.3 | 1.7 | 1.8 | 92 |
| FHHNC (CLDN16) | 3.77 | 0.43 | 24.2 | 0.88 | 1.1 | 1.1 | 2.2 | 82 |

### Trials and challenge tests

| Target | Source | Published | Model |
|---|---|---|---|
| Gitelman baseline K on K/Mg supplements | Blanchard 2015 | 2.8 ± 0.4 | 2.91 (fitted) |
| ΔK indomethacin 75 mg / amiloride 20 mg / eplerenone 150 mg | Blanchard 2015 | +0.38 / +0.19 / +0.15 | +0.39 / +0.30 / +0.16 (fitted) |
| Indomethacin is the most effective of the three | Blanchard 2015 | yes | yes |
| Indomethacin lowers eGFR and renin in Gitelman | Blanchard 2015 | both fall | 0.93 and 0.84 of baseline |
| eGFR unchanged on eplerenone | Blanchard 2015 | no change | 0.99 |
| eGFR on vs off long-term indomethacin (antenatal Bartter) | Reinalter 2001 | 67.4 / 96.5 = 0.70 | 0.61 |
| Urinary PGE2 on indomethacin / on a COX-2 inhibitor | Reinalter 2002 | normalised by both | 1.33 / 1.65 × ULN |
| COX-2 selective arm spares the GI mucosa | Reinalter 2002; Vaisbich 2004 | fewer GI effects | injury ratio 0.07 (0.04 vs 0.52) |
| Thiazide challenge ΔFE-Cl: Gitelman / healthy | Colussi 2007 | < 2.3 % / > 2.3 % | 0.09 % / 4.27 % |
| Furosemide challenge ΔFE-Cl: SLC12A1 / CLCNKB / healthy | Nozu 2010 | none / normal / normal | 0.03 % / 11.7 % / 7.8 % |
| Thiazide challenge in CLCNKB | Nozu 2010 | absent | 0.12 % |
| FE-Cl > 0.5 % in every genotype before supplementation | Walsh 2018 | all patients | min 0.79 % |
| Nephrocalcinosis at 10 y: SLC12A1/KCNJ1 majority, CLCNKB 1/17, SLC12A3 none | Walsh 2018 | — | index 0.74 (SLC12A1) / 0.00 (CLCNKB) / 0.00 (SLC12A3) |
| eGFR at 10 years, SLC12A1 | Walsh 2018 | 71 (IQR 46–74) | 75 |
| Height velocity on supplements; gain on indomethacin | Walsh 2018; Reinalter 2001 | impaired, catch-up on COX inhibition | 3.8 cm/y, +0.29 cm/y |
| Untreated Gitelman QTc | Bettinelli 2002 | 444–504 ms in 11/27 | 441 ms |
| Serum Mg ordering: Gitelman and Bartter III below antenatal Bartter | Peters 2002; Walsh 2018 | yes | 0.54 / 0.34 vs 0.68–0.87 |
| Urinary Ca/Cr: Bartter > 0.20 > Gitelman | Bettinelli 1992 | threshold 0.20 | 0.91 vs 0.077 |

Mechanism falsifiers that pass: KCl lowers bicarbonate in Gitelman while potassium without chloride does not; magnesium repletion adds to the potassium rise beyond KCl alone; chronic loop blockade phenocopies Bartter including hypercalciuria; chronic thiazide phenocopies Gitelman including hypocalciuria and hypomagnesaemia; claudin-16 loss wastes magnesium and calcium without hypokalaemic alkalosis; ROMK loss (Bartter II) gives milder hypokalaemia than NKCC2 loss.

## 5. Recorded misses (2 of 78)

| Check | Published | Model | Comment |
|---|---|---|---|
| Aldosterone drive on eplerenone 150 mg | ×3 | ×1.26 | The model reproduces the ΔK and the unchanged eGFR but not the size of the compensatory aldosterone rise. |
| Aldosterone drive on amiloride 20 mg | ×3 | ×1.21 | Same loop: the renin response to the modest natriuresis these drugs cause is too small. |

Other known limitations: serum sodium is fixed by osmoregulation, so mild hyponatraemia and water-balance disorders are not represented; calcium is a urinary mass balance only (no PTH, vitamin D or bone); nephrocalcinosis and nephron loss are empirical first-order processes; antenatal presentation (polyhydramnios, prematurity) and the postnatal resolution of the MAGED2 form are on the map but not in the equations; the genotype parameters FTAL/FDCT are assumptions about residual function, not values fitted to each variant's in-vitro conductance.

## 6. Files

- `bgs_mrgsolve_model.R` — v2.0, 31 ODE states, 10 genotype presets, 12 scenarios, `bgs_validate()` (78 checks).
- `bgs_calibration.csv` — every check with its bounds, source and verdict.
- `bgs_scenarios.csv` — the 12 regimens at steady state.
- `bgs_shiny_app.R` — 9-tab dashboard that sources the model file.
- `bgs_qsp_model.dot/.svg/.png` — redrawn map (101 nodes, 11 clusters, 149 edges, 150 dpi PNG).
- `bgs_references.md` — 71/71 PMIDs verified.
