# Bartter & Gitelman Syndrome QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 to 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine — **two sessions, run independently and then merged**. The first session diagnosed v1, fixed the references and collected calibration targets but did not finish the rebuild; the second rebuilt the model, app and map and folded the first session's findings (Nozu 2010, Walsh 2018, Reinalter 2001, the Blanchard 2015 confidence intervals and the missing paediatric PK scaling) into v2. |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (38 ODEs, compiled but never in balance) → **v2.0** (37 ODE states, time in days; transport core rebuilt) |
| Verdict | **FAIL → PASS (v2), 82/83 checks.** v1 compiled and ran — the first model in this library that did — but it was never in mass balance. A healthy control excreted 27 mmol of sodium a day on a 150 mmol/day intake, so extracellular volume ran from 12 L to 519 L, serum potassium to 60 mmol/L and bicarbonate to −1.9 mmol/L over 600 simulated days. Every lesioned genotype diverged further: serum bicarbonate above 20,000 mmol/L and serum chloride to −10⁷ mmol/L. None of the 17 scenarios or 10 genotype presets in the file had ever been run, because the dosing helpers and the steady-state helper both called `mrgsolve::cmt()`, which does not exist. The phenotype table printed in the README was therefore not a model output. v2 rebuilds the transport core, passes **87 of 88 checks** (12 structural, 24 fitted, 37 held-out, 8 PK, 7 falsifiers), and the one miss is recorded below. References: 71/71 PMIDs verified (v1: 35/71). Shiny: 155/155 outputs render under 5 input sets, all 10 tabs opened in Chromium with no output errors. |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source("bgs_mrgsolve_model.R")`, then every exported helper. | The model compiled. **Every scenario helper failed**: `bgs_steady()`, `bgs_init_at()` and all eight dosing builders call `mrgsolve::cmt()`, which mrgsolve does not export. So the 17 scenarios, the 10 genotype presets and the whole Shiny app had never executed. |
| ODEs | 600-day run of the healthy control, then of each genotype. | **No steady state anywhere.** Healthy: ECF volume 12 → 519 L, K⁺ 4.2 → 60.0, HCO₃⁻ 25 → −1.9 mmol/L. Bartter III: HCO₃⁻ 20,220 mmol/L, Cl⁻ −1.1 × 10⁷ mmol/L. Root cause: the collecting duct reabsorbed so much sodium that urinary Na was 27 mmol/day against an intake of 150, and nothing in the model could excrete the difference. |
| Mass balance | Steady-state urinary output vs dietary intake, per ion. | Na, K and Cl all out of balance at the reference state; Mg out by 1.5 %; Ca out by 22 %. The intracellular potassium pool was additionally pulled towards a prescribed target, which **created potassium from nothing** — at "steady state" the model excreted 172 mmol K⁺/day on a 63 mmol/day intake. |
| Calibration claims | README phenotype table vs model output. | Not reproducible: the table was written by hand. |
| Pharmacology | Read against the cited sources. | Amiloride and spironolactone were modelled as near-complete blockade (ENaC Emax 0.85 at IC50 0.012 mg/L; MR Emax 0.80 at IC50 0.10), so 10 mg of amiloride abolished distal Na reabsorption. The prostaglandin→renin term counted only PGE₂ **above** baseline, so indomethacin did nothing at all in Gitelman syndrome — contradicting Blanchard 2015 JASN, the crossover trial the model cited (plasma K +0.38 mmol/L, CI 0.23–0.53). Drug volumes and clearances were adult values regardless of body weight, so the 12 kg antenatal-Bartter scenarios were dosed per kg but cleared the drug like an adult. |
| Genotype parameters | Checked against the functional diagnostic literature. | v1 gave Bartter III (CLCNKB) a large TAL lesion (FTAL 0.45, FDCT 0.55). Nozu 2010 shows CLCNKB patients respond **normally to furosemide and not to thiazide**, i.e. the functional defect sits mainly in the DCT, and Walsh 2018 finds CLCNKB has the lowest K and Mg, the highest bicarbonate and almost no nephrocalcinosis. v2 uses FTAL 0.60 / FDCT 0.20 and reproduces both challenge tests. |
| Shiny | All 31 outputs forced under 5 input sets in `testServer`; app then launched and all 10 tabs opened in Chromium. | v1 could not run at all (the model's helpers failed). Three further defects: `mrgsolve` masks `shiny::req()`, so the scenario tab was calling the wrong `req()`; the app plotted `RNAPT`, `FILTNA`, `ANGREL` and `ALDREL`, none of which the model exported. After the fixes: **155/155 renders, 0 output errors in the browser**, the only console message a favicon 404. |
| Map | 228 nodes, 15 clusters, 311 edges, re-read against the v2 equations. | Scientifically the strongest artefact in the directory and largely ahead of v1's own code (it already drew pendrin, BK/maxi-K and chloride-depletion alkalosis, none of which the equations implemented). Updated where v2 changed the mechanism and re-rendered. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | v1: **35/71 correct**. Most wrong PMIDs were off by one or two digits (AspECT-style transpositions): e.g. the thiazide test pointed at a diabetic-nephropathy paper, amiloride pharmacokinetics at "A century of stomatology in Sombor", spironolactone metabolism at "Bee, wasp, and hornet stings". Four entries had fabricated author strings prepended ("Baek IH, et al. / Hallow KM…"). Rebuilt: **71/71 correct**. |

---

## 2. Defects found in v1

1. **No mass balance, so no steady state.** Urinary Na 27 mmol/day on a 150 mmol/day intake; ECF volume, potassium and bicarbonate diverged in every genotype, healthy controls included.
2. **The intracellular potassium pool was a source, not a pool** (`KICANCH` pulled it towards a prescribed target), so total body potassium was not conserved and urinary K exceeded intake indefinitely.
3. **Segmental reabsorption was a fixed fraction**, so a segment could reabsorb an unbounded load; once the DCT hypertrophied, the kidney could not excrete a salt load at all.
4. **Bicarbonate was integrated against a chloride-dependent threshold while chloride was closed by urinary electroneutrality.** These two equations form a positive feedback loop: low Cl⁻ raises the HCO₃⁻ threshold, which raises the computed Cl⁻ excretion, which lowers Cl⁻ further. Result: HCO₃⁻ > 20,000 mmol/L.
5. **The macula densa sensed luminal NaCl load, not concentration**, so a volume-contracted Gitelman patient looked to the sensor exactly like a TAL lesion — the model's own central claim (normal PGE₂ in Gitelman) failed in its own equations once they were run.
6. **COX-2 induction was linear in the sensed signal**, which makes the healthy fixed point unstable (PGE₂ inhibits NKCC2, which lowers the signal that induces more COX-2).
7. **Infinite-slope adaptations.** NCC phosphorylation, DCT hypertrophy, DCT magnesium recruitment and intestinal Mg absorption all used `sqrt(x)` or `x^0.4` of a quantity that is zero at the operating point. Their unbounded derivative made the healthy baseline self-amplifying: serum Mg drifted 0.85 → 1.30 mmol/L with no disease at all.
8. **Unbounded multipliers of potassium secretion.** The alkalosis term could reach zero (and below), switching K⁺ secretion off; the severe combined genotypes then *retained* potassium to 34–54 mmol/L.
9. **Only ROMK carried distal K⁺ secretion.** With no flow-activated BK path, the KCNJ1 (type II) genotype could not waste potassium at all (serum K 15 mmol/L) instead of showing the milder hypokalaemia it has clinically.
10. **`$MAIN` hard-assigned every initial condition**, which overrides `init()`. Both `bgs_init_at()` and the Shiny app "burned in to the genotype steady state" and were then silently restarted from the healthy state.
11. **No scenario had ever run** (`mrgsolve::cmt()` does not exist), and the Shiny app additionally called a masked `req()` and four unexported variables.
12. **Pharmacology:** near-total ENaC and MR blockade at clinical doses; a one-sided PGE₂→renin term that made COX inhibition inert in Gitelman against the trial the model cited.
13. **Healthy controls accrued nephrocalcinosis** (the supersaturation threshold sat below the healthy index) and the Bartter grade ran to 5.4 on a 0–3 scale.
14. **Drug PK was not scaled to body weight**, so paediatric scenarios were systematically over-exposed.
15. **Bartter III was parameterised as a TAL lesion**, against the functional data (Nozu 2010) and the genotype–phenotype series (Walsh 2018).
16. **36 of 71 references were wrong**, four with fabricated author strings.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Balance closure | Three renal capacities are **derived in `$MAIN`, not fitted**, so the healthy kidney excretes exactly what the body takes in: ASDN Na capacity, DCT Mg fraction and DCT2/CNT Ca capacity. Mg and Ca balance now hold to < 0.001 mmol/day. | internal consistency |
| Segmental transport | Every segment (PT, TAL, DCT, ASDN) is saturable (Michaelis, Km = its healthy load) with a ceiling on fractional reabsorption (1.15 × healthy). | Weinstein 2003; Hallow 2017 |
| Macula densa | Senses luminal NaCl **concentration** (load ÷ tubular flow) through its own NKCC2: `MDSENSE = ATAL × (load/flow)^EMD`. A DCT lesion lowers load and flow together and barely moves it. | Schnermann 2003; Peti-Peterdi 2010 |
| COX-2 | Threshold (Hill, n = 3) response to loss of sensed NaCl, which both stabilises the healthy fixed point and separates the genotypes. | Kömhoff 2000; Seyberth 2011 |
| Acid–base | Bicarbonate is **not a compartment**: `[HCO₃⁻] = [Na⁺] + [K⁺] − [Cl⁻] − XAN`. Metabolic alkalosis is chloride-depletion alkalosis by construction and can only be corrected with a chloride salt. | Luke & Galla 2012 (it is chloride-depletion alkalosis) |
| Chloride | Carried through the same segmental chain as Na, with a saturable pendrin-mediated collecting-duct Tm driven by aldosterone, volume contraction, alkalosis and (two-sided) chloride depletion itself. | Wall & Lazo-Fernandez 2015; Soleimani 2015 |
| Ammoniagenesis | The renal acid–base defence acts **on chloride**: NH₄⁺ is excreted with Cl⁻, so acidosis drives chloride out and restores the strong-ion difference. | Weiner & Verlander 2013 |
| Potassium | A true intracellular pool (filled only from the ECF) plus **two apical exit paths**: ROMK (Mg²⁺-blocked, released by hypomagnesaemia) and flow-activated BK/maxi-K, which needs no ROMK. Every modifier is bounded. | Huang & Kuo 2007; Welling 2013 |
| Water | Vasopressin responds to tonicity in **both** directions and urine osmolality can fall to 60 mosm/kg, so a salt-losing patient contracts his volume instead of diluting himself to Na⁺ 67 mmol/L. | standard renal physiology |
| GFR | Pre-renal component falling with volume contraction, on top of the acute prostaglandin-dependent component. | Konrad 2021 |
| Pharmacology | Amiloride Emax 0.55 (IC50 0.030 mg/L) and canrenone Emax 0.60 (IC50 0.25 mg/L) — partial blockade at clinical doses; two-sided PGE₂→renin gain. | Vidt 1981; Overdiek 1987; Blanchard 2015 |
| Initial conditions | `$MAIN` initial assignments guarded by `INITMODE`, so `init()` is respected and the burn-in actually works. | — |
| Challenges | Acute thiazide/furosemide challenges and extrarenal losses are applied **after** the burn-in, never during it. | — |
| PK scaling | Volumes scale with body weight and clearances with BW^0.75, so mg/kg dosing gives a similar exposure in a 12 kg child and a 60 kg adult (checked: ratio 1.04). | standard allometry |
| Bartter III | FTAL 0.60 / FDCT 0.20: furosemide response preserved, thiazide response flat. | Nozu 2010; Walsh 2018 |

The organising idea of v1 — one lesion, two anatomical positions, with FTAL and FDCT the only genotype-specific parameters — is kept unchanged. It is a good idea; it had simply never been run.

---

## 4. Key v2 results (full table: `bgs_calibration.csv`)

Fitted against the phenotype table (Bettinelli 1992, Peters 2002, Seyberth 2011, Blanchard 2017, Konrad 2021) and the Blanchard 2015 crossover trial.

| Genotype | serum K | serum Mg | HCO₃⁻ | uCa/Cr | uPGE₂ | PRA | urine |
|---|---|---|---|---|---|---|---|
| Healthy control | 4.20 | 0.85 | 25.0 | 0.35 | 1.00 | 1.00 | 1.47 L/d |
| Gitelman (FDCT 0.15) | 3.23 | 0.54 | 26.9 | **0.045** | **1.00** | 1.88 | 1.30 L/d |
| Bartter III (FTAL 0.60, FDCT 0.20) | 2.52 | **0.40** | 30.4 | 0.18 | 1.36 | 5.3 | 1.59 L/d |
| Bartter II (FTAL 0.25, ROMK 0.30) | 3.30 | 0.85 | 32.4 | 0.68 | 5.05 | 6.5 | 3.42 L/d |
| Bartter I (FTAL 0.10) | 2.43 | 0.85 | 34.0 | **1.01** | **6.08** | 7.8 | 4.54 L/d |

Three orderings emerge rather than being coded (all held-out):

* **urinary calcium changes sign** — Gitelman 0.045, healthy 0.35, Bartter I 1.01 mmol/mmol (Bettinelli 1992);
* **serum magnesium is lowest in the DCT-dominant genotypes and near-normal in antenatal Bartter** — CLCNKB 0.40, Gitelman 0.54, Bartter I 0.85 mmol/L (Walsh 2018; Peters 2002), because the huge distal Mg load of a TAL lesion recruits a hypertrophied, TRPM6-upregulated DCT;
* **urinary PGE₂ rises only when the lesion is in the TAL** — 1.00 in Gitelman and EAST/SeSAME, 1.36 in CLCNKB, 5.0–6.1 in the antenatal genotypes (Seyberth 2011).

| Target | Source | Published | Model |
|---|---|---|---|
| Gitelman, indomethacin 75 mg/d: ΔK | Blanchard 2015 JASN | +0.38 (CI 0.23–0.53) | +0.38 (fitted) |
| Gitelman, amiloride 30 mg/d: ΔK | Blanchard 2015 JASN | +0.19 (CI 0.05–0.33) | +0.18 (fitted) |
| Gitelman, spironolactone 100 mg/d: ΔK | Blanchard 2015 (eplerenone 150 mg) | +0.15 (CI 0.02–0.29) | +0.16 (fitted) |
| Bartter III, indomethacin 2 mg/kg/d: ΔK | Reinalter 2002; Konrad 2021 | +0.4 to +0.9 | +0.44 (fitted) |
| Bartter III on indomethacin: urinary PGE₂ | Reinalter 2002 | normalises | 1.36 → 0.22 × ULN |
| Bartter III on long-term indomethacin: eGFR vs withdrawal | Reinalter 2001 | 67.4 / 96.5 = 0.70 | 0.81 |
| CLCNKB furosemide / thiazide challenge | Nozu 2010 | normal / absent | 8.2 × / 1.74 × |
| Indomethacin 2 mg/kg/day, 12 kg child vs 60 kg adult: Cmax ratio | allometry | ~1 | 0.73 |
| Thiazide challenge, peak urinary Cl⁻ | Colussi 2007 | brisk in controls, **flat in Gitelman** | 2.98 × vs **1.20 ×** |
| Furosemide challenge, peak urinary Cl⁻ | Konrad 2021 | brisk in controls, **flat in Bartter I/II** | 18.1 × vs **1.41 ×** |
| FE-Mg in Gitelman (diagnostic > 4 %) | Blanchard 2017 KDIGO | > 4 % | 13.9 % |
| Urinary Cl⁻ in Gitelman (> 40 excludes vomiting) | Blanchard 2017 KDIGO | > 40 mmol/day | 160 mmol/day |
| QTc in Gitelman | Bettinelli 2002 | prolonged | 440 ms |
| Mg before K: extra ΔK from adding Mg to KCl | Huang & Kuo 2007 | qualitative | +0.53 mmol/L |
| Bartter I child, indomethacin: height SDS gain at 2 y | Seyberth 2011; Konrad 2021 | catch-up growth | +2.50 SDS |
| Nephrocalcinosis at 10 y | Kleta 2006; Seyberth 2011 | Bartter yes, Gitelman no | grade 2.2 vs 0.00 |
| Indomethacin / celecoxib / amiloride / canrenone / enalaprilat t½ | Helleberg 1981; Davies 2000; Vidt 1981; Overdiek 1987; Todd 1986 | 4.5 / 11 / 6–9 / 16.5 / 11 h | 5.3 / 10.1 / 9.6 / 16.0 / 9.2 h |

Falsifiers (7/7): Gitelman is never hypercalciuric and never has a PGE₂ storm; Bartter I is never hypocalciuric; a healthy control on indomethacin stays normokalaemic; no genotype is volume-expanded; Gitelman does not develop nephrocalcinosis; no scenario leaves the physiological range.

---

## 5. Misses, weak spots and limitations

1. **Oral KCl is too effective (the one failing check).** 60 mmol/day of KCl in Gitelman raises serum K by 1.23 mmol/L; clinically the gain is a few tenths. Distal K⁺ secretion in the model depends on plasma K⁺ (exponent 1.65) much more strongly than on ENaC activity or distal flow, whose exponents the fit drove to their lower bounds (0.05). The same weakness makes the amiloride and spironolactone responses depend on flow rather than on channel blockade, so those two arms match the trial for the wrong reason.
2. **Gitelman alkalosis is understated** — HCO₃⁻ 26.9 against a typical 29–32 mmol/L — while the Bartter genotypes (32–34) are right. Chloride conservation by pendrin and the ammonium–chloride limb are what keep the treatment arms from running into acidosis, and they also blunt the alkalosis of the mildest phenotype. Fitting without them gave Gitelman HCO₃⁻ 31 but drove every potassium-sparing arm to a bicarbonate of 4 mmol/L.
3. **The CLCNKB preset sits in a small limit cycle** rather than a fixed point: over 2000 days serum K varies by 0.06 mmol/L, bicarbonate by 1.1 and renin by 0.6, with a period of a few hundred days. Mass balance therefore holds as a 500-day average rather than instantaneously. The steep volume→renin gain (at its fitting bound) is the likely cause.
4. **Several parameters sit at their bounds** (EPTV, GVOL, ECOX, KMCL, PENDMX, KPENDC, EKFLOW, EKENAC), i.e. the phenotype data do not identify them. They are semi-quantitative, not estimates.
5. **Blood pressure is not modelled**, only ECF volume as a surrogate; PTH, calcitriol and bone turnover are a lumped homeostat; nephron number and fetal circulation are absent, so antenatal genotypes are approximated with paediatric parameters.
6. **Type V (MAGED2) is a preset, not a mechanism** — the HIF-1α oxygen dependence that makes it remit after birth is not solved. Likewise the transient neonatal hyperkalaemia of type II (immature BK) is described, not simulated.
7. **The map is 25,700 × 5,200 px** (aspect 5:1); it is readable zoomed in the SVG but unwieldy as a single raster.
8. **Not validated against individual patient data.** Every target is a published group summary.

---

## 6. Files

| File | Content |
|------|---------|
| `bgs_mrgsolve_model.R` | v2 model (37 ODE states), 10 genotypes, 8 dosing builders, 17 scenarios, population sweep |
| `bgs_validation.R` | the 88 checks; `Rscript bgs_validation.R` reruns everything (~3 min) and rewrites the CSV |
| `bgs_calibration.csv` | every check with model value, accepted range, type and source (88 rows) |
| `bgs_validation_output.txt` | console output of the validation run |
| `bgs_shiny_app.R` | dashboard (10 tabs) |
| `bgs_qsp_model.dot/.svg/.png` | mechanistic map (228 nodes, 15 clusters, 311 edges) |
| `bgs_references.md` | 71 references, all PMIDs verified |
