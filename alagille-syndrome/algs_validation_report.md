# Alagille syndrome QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-07-30, "44 ODEs, 15 scenarios") → **v2.0** (this validation, 34 ODE states, days) |
| Verdict | **v1: fail.** It compiled and ran, but its healthy liver was cholestatic (serum bile acid 82 µmol/L, GGT 121 U/L, cholesterol 301 mg/dL, itch 1.3 at a normal duct:portal-tract ratio), serum bile acid did not depend on disease severity (224–239 µmol/L while bilirubin went from 1.5 to 16 mg/dL), and its headline "GALA cut-point" result was numerology. **v2 passes with recorded misses:** 44 of 47 calibration targets fall within range; §5 lists the 3 misses. |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | v1 run as shipped (`ALGS_RUN_ALL=TRUE Rscript algs_mrgsolve_model.R`). v2 runs with `Rscript algs_mrgsolve_model.R` (~90 s): steady-state checks, 10-scenario table, duct-capacity sweep, 47-target calibration, `algs_calibration.csv`. | v1 ran (4 s). v2 runs end to end. |
| ODEs | Units (days; µmol/kg; mg/dL). Fixed points: healthy liver for 5 years, and an ALGS patient with the slow structural states frozen for 1 year. Whole-body bile-acid mass balance (faecal + urinary = synthesis). | Healthy drift 4 × 10⁻¹³; ALGS fast-state drift 6 × 10⁻¹³; mass balance 1.000 in both. |
| Calibration | 47 targets: structural (3), physiology (4), natural history (17: GALA, ChiLDReN, Perez), ASSERT (8, 2:1 virtual trial), ICONIC (5, including the randomised withdrawal), ITCH dose-ranging (2), maralixibat-vs-GALA EFS (1), PEBD (4), pharmacology (3). Trial baselines are model outputs: virtual children are simulated from 6 months, screened at trial entry on their own sBA, itch and bilirubin, then treated. | 44/47 within range |
| Shiny | 10 outputs forced in `shiny::testServer` under 6 input sets plus the three action buttons (67 renders). Then the app was launched in headless Chromium and all 10 tabs opened, including a natural-history run and a virtual ASSERT. | 67/67 renders; 0 `shiny-output-error`; 0 page errors |
| Map | Checked labels against the abstracts and the v2 ODEs; inhibition and direction semantics. Corrected and re-rendered to SVG and 150 dpi PNG. | §6 |
| References | `python3 scripts/validate_refs.py alagille-syndrome/algs_references.md`; topical relevance read by hand. | v1 152/154 titles matched but 2 entries were broken, 7 were off-topic and the GALA cohort paper was missing → v2 **146/146** |

## 2. Defects found in v1

### Physiology and ODEs
1. **The healthy liver was cholestatic.** With a normal duct:portal-tract ratio (DPR 1.2) and normal duct capacity, v1 gave serum bile acid 82 µmol/L (normal < 10), GGT 121 U/L, cholesterol 301 mg/dL, itch 1.3/4 and a hepatocyte bile-acid load 31 % of the ALGS level. The cause was a large constitutive basolateral efflux (5.4/d) and linear hepatic reuptake: the model had no state in which bile acids stayed in the enterohepatic circulation.
2. **Serum bile acid did not depend on severity.** Across DPR 0.10–0.45, sBA stayed at 224–239 µmol/L while bilirubin went from 16.2 to 1.45 mg/dL. GALA reports a correlation of 0.47 between them (Perez 2025). The trial baseline sBA of ~237 was therefore built into every patient, and the model could not represent a trial population.
3. **Bilirubin was an algebraic function, not a mass balance** (`BILMIN + KBILC/JCAP + KBILF·FIB²`, with one assumed anchor of 3.5 mg/dL for the ASSERT population).
4. **Synthesis feedback could not be checked.** CYP7A1 started at a hard-coded 2.14× and FGF19 at 0.04; these were set to make the baseline match rather than derived.
5. **Hepatocyte injury was the same in every patient** (the load variable was ~1.0 at every DPR), so fibrosis and the liver hazard did not track disease severity except through an imposed FIB² term on bilirubin.
6. **Population survival used a gamma-frailty formula fitted to three GALA points** (variance 2.94) on top of a single deterministic patient. There was no virtual population, so GALA's bilirubin strata could not be reproduced and the hazard ratio for maralixibat was computed from one patient's cumulative hazards.
7. **Drug dosing was a continuous infusion** of the daily dose (with a bolus check that gave a 4–6 % difference).

### Claims that do not hold
8. **"The model's responder boundaries land on the GALA cut-points" (Axis 2) is numerology.** GALA's 5.0 and 10.0 mg/dL are round categories chosen by the investigators, not estimated thresholds. Their ratio is 2.00 by construction. The v1 boundaries depended on an assumed bilirubin anchor (scenario 6b moved them from 3.7 to 7.1 mg/dL), and the agreement of a ratio of 1.97 with 10/5 is not evidence of anything. The Shiny app and map presented it as a finding.
9. **The Stevens-exponent and Weber–Fechner psychophysics (Axis 3)** were consequences of v1's own itch parameterisation, not of the trial data.
10. **The map and the code disagreed** on the central result: the map said "n = 1.5 predicts HR 0.49 … residual 0.62 … MRX HR 0.305 requires n ≈ 2.5"; the code printed HR 0.445 at n 1.6, 0.414 at n 1.85 and needed n ≈ 2.9.
11. Scenario code used hard-coded numbers in place of parameters (e.g. `* 0.12` for the fatal fraction in scenario 13).

### Shiny app
12. Required the `DT` package, which is outside the library's stack.
13. Non-IBAT agents (UDCA, cholestyramine, rifampicin, naltrexone, PEBD, MCT) ignored the "treatment start" slider and acted from day 0.
14. The "Duct threshold" tab drew GALA's categories as vertical lines and titled the plot "the boundaries land on GALA's cut-points".

### References (v1: 154 entries)
15. **Two entries were broken.** #37 ("Abstract: Normal Serum IgG4 in Biopsy Proven IgG4 Related Hypophysitis") is unrelated to ALGS. #74 had no title, authors or journal (PMID 42330149 has no PubMed title).
16. **Seven were off-topic** for this model: liver stiffness after meals, TAVI with pulmonary hypertension, aortic homografts for pulmonary atresia, a PPAR review, a PBC review, Wilms tumour after transplant, and a biliary atresia case report filed under antipruritic therapy.
17. #83 was an erratum ("Correction to: Odevixibat: First Approval") instead of the article (PMID 34499340).
18. **The GALA cohort paper (Vandriel 2023, PMID 36036223) was missing**, although its numbers were the model's main natural-history target. The 5-year native liver survival of 66.8 % that v1 used is not in the abstract and could not be verified; v2 uses the 10- and 18-year values, which are.

### Map
19. "JAG1 94.3 % / NOTCH2 2.5 % of GALA genotyped" could not be verified from the GALA abstract; ChiLDReN (Kamath 2020) reports 91 % and 4 %.
20. "Baseline synthesis ~5 µmol/kg/h" (120 µmol/kg/d) was ten times the textbook value; "synthesis reserve 4–8×"; "renal BA excretion minor" (in a duct-limited liver it is the main exit); transplant survival figures (91.0 / 88.0 %, graft 86.3 / 83.4 %) not traceable to any cited abstract.
21. PEBD was drawn as ASBT inhibition ("ε → 0"). PEBD diverts bile through a stoma before it reaches the gut.

## 3. The v2 model (34 ODE states, days, bile acid in µmol/kg)

**Bile-acid system (7 states: BAH, BAL, BAI, BAC, BAS, FGF19, CYP).**
- Hepatocyte export is saturable with Vmax = duct capacity JCAP = 800 µmol/kg/d × (DPR/1.2)³: twice the normal biliary output, falling with the number and calibre of ducts. Km 2 µmol/kg, so a healthy liver sits at its own Km.
- Basolateral efflux (MRP3/MRP4/OSTα-β): 1/d constitutive, up to 11× when hepatocyte load exceeds 1.5× normal. Hepatic uptake from blood is saturable (hepatic plasma flow 17 L/kg/d × extraction 0.9, half-saturated at 20 µmol/L) and NTCP is down-regulated with load.
- Renal clearance: 0.004 L/kg/d, up to 16× with load (sulfation, MRP4). In a duct-limited liver this is the main exit, so at steady state sBA ≈ (synthesis − faecal loss) / renal clearance.
- Ileum: fractional reabsorption 0.97, reduced by ASBT blockade or by sequestrant binding. Faecal loss from the colon.
- Synthesis: CYP7A1 derepressed up to 3× when ileal FGF19 falls (FGF19 follows ileal uptake) and repressed by hepatic FXR in proportion to excess load.
- Healthy state: sBA 3.1 µmol/L, enterohepatic share of hepatocyte input 0.97, faecal + urinary = synthesis.

**IBAT inhibitor (4 states).** Daily bolus doses (`ev()`, µg/kg) into the upper gut → terminal ileal lumen → colon; 0.5 % absorbed (illustrative; both labels report minimal absorption). ASBT occupancy RO with binding 0.010 per µg/kg ileal drug and release 0.7/d; blockade = 0.95 × RO. Maralixibat potency 0.25 per µg/kg relative to odevixibat, so 380 µg/kg/d gives a little less than odevixibat 120 µg/kg/d.

**Liver (5 states).** DPR matures towards an individual ceiling (t½ 2.5 y) and is lost slowly with fibrosis. The ductular reaction follows hepatocyte injury × biliary stasis, where stasis is (1.2/DPR)^1.5, the same duct deficit that limits bilirubin. Stellate cells and fibrosis (0–4) follow the ductular reaction. Bilirubin is a mass balance: production 4 mg/kg/d, hepatobiliary clearance 0.8 L/kg/d × (DPR/1.2)^1.5 × (1 − 0.5 (FIB/4)²) plus renal clearance of conjugated bilirubin.

**Chemistry, itch, nutrition (13 states).** GGT from the ductular reaction; ALT from hepatocyte injury; lipoprotein X and cholesterol from injury; xanthoma above 500 mg/dL. Itch = 4·D²/(1.6² + D²), with D = sBA/100 (fast arm) + 0.3 × excess autotaxin/LPA (slow arm, driven by the ductular reaction), relaxing at 0.15/d. A placebo/observer effect is applied to the reported score only. Duodenal bile-acid concentration scales with the square root of the bile reaching the gut; fat absorption = 0.50 + 0.46 × micellar term (CMC 2 mM). Vitamins D, E, K, A, IGF-1 (GH resistance with injury) and height z.

**Portal hypertension and hazards (6 states).** Platelets fall with a fibrosis-driven portal-pressure index. Cumulative hazards:
- itch-driven transplant or diversion: 1.14 × 10⁻⁵/d × (itch/3)^1.40 × (1 + 0.5 xanthoma); 75 % of these are transplants
- cholestatic transplant: 1.22 × 10⁻⁴/d × (bilirubin/5)^1.55 × (sBA/100)^0.96
- clinically evident portal hypertension (CEPH): 0.0254/d × (FIB/4)^7.02; 25 % of this also adds to transplant
- non-hepatic death: cardiac (decaying with age) plus vascular. Not calibrated.

**Virtual population.** Each child starts at 6 months: DPR log-normal (median 0.16, SD 0.42 on the log scale), a maturation ceiling 1 + 2.25 × log-normal(0, 0.55) times DPR (capped at 1.2), individual renal clearance (SD 0.45), fibrosis susceptibility (0.5) and itch sensitivity (0.2). Population survival is the mean of the individual survival curves; hazard ratios are ratios of expected events per person-year.

**Fitting.** Three steps, each on its own targets:
1. VP duct distribution and maturation rate (3 parameters, Nelder–Mead on 300 children) to ChiLDReN median bilirubin <1 y and ≥13 y. GGT scale set to ChiLDReN <1 y.
2. ASBT binding rate set to the ASSERT sBA change (the itch weights set the ASSERT itch changes; the placebo/observer effect is 0.8 points). ICONIC and ITCH were held out.
3. Seven hazard parameters fitted post hoc on 500 virtual children (hazards are integrals of model states, so they do not change the trajectories) to GALA native liver survival and adverse liver events at 10 and 18 y, the GALA transplant hazard ratios by bilirubin stratum, and the Perez first-year sBA split. The CEPH ratios, ChiLDReN growth and GGT at ≥13 y, and maralixibat-vs-GALA EFS were held out.

### Scenarios (typical trial patient: 5.5 y, DPR 0.35, bilirubin 3.1 mg/dL, F1.5; 24 weeks)

| Scenario | sBA 0 → 24 wk (µmol/L) | Change | Itch 24 wk | ALT | Cholesterol | Fat absorption | Vitamin D status |
|---|---|---|---|---|---|---|---|
| Untreated | 202 → 203 | +1 % | 2.52 | 138 | 427 | 0.69 | 0.55 |
| Odevixibat 120 µg/kg/d | 202 → 141 | −30 % | 1.82 | 136 | 422 | 0.69 | 0.55 |
| Maralixibat 380 µg/kg/d | 202 → 151 | −25 % | 1.95 | 136 | 423 | 0.69 | 0.55 |
| Maralixibat 380 µg/kg BID | 202 → 117 | −42 % | 1.47 | 135 | 419 | 0.69 | 0.55 |
| UDCA 20 mg/kg/d | 202 → 201 | 0 % | 2.49 | 115 | 373 | 0.70 | 0.57 |
| Cholestyramine (20 % luminal binding) | 202 → 144 | −29 % | 1.86 | 136 | 422 | 0.64 | 0.48 |
| Rifampicin | 202 → 172 | −15 % | 2.14 | 171 | 425 | 0.69 | 0.55 |
| Naltrexone | 202 → 203 | +1 % | 1.89 | 138 | 427 | 0.69 | 0.55 |
| PEBD (50 % of bile diverted) | 202 → 66 | −67 % | 0.66 | 130 | 409 | 0.62 | 0.45 |
| Odevixibat + MCT and vitamins | 202 → 141 | −30 % | 1.82 | 136 | 422 | 0.69 | 1.18 |

The response is set by duct capacity. In the sweep (odevixibat, 24 weeks) the sBA fall is 2 % at DPR 0.15 (bilirubin 8.6), 19 % at 0.30 (3.7), 48 % at 0.40 (2.5) and 93 % at 0.55 (1.6). Below a bilirubin of ~3 mg/dL less than 30 % of the bile acid can be diverted, because duct capacity is below the synthesis rate and most bile acid leaves in urine, out of the drug's reach. Odevixibat does not change bilirubin. A sequestrant lowers fat absorption and vitamin status (it binds inside the micellar window); an IBAT inhibitor does not.

## 4. Calibration (algs_calibration.csv)

`use`: cal = fitted to this target; pred = not fitted; lit = physiology check; structural = fixed-point test; assumption = design choice checked for plausibility.

| Group | Target | Model | Observed | Range | Within | Use |
|---|---|---|---|---|---|---|
| structural | Healthy liver: max drift of 13 states over 5 y | 3.6e-13 | 0 | 0–1e-4 | yes | structural |
| structural | Healthy liver: (faecal + urinary BA) / synthesis | 1.000 | 1 | 0.999–1.001 | yes | structural |
| structural | ALGS patient, slow states frozen: fast-state drift over 1 y | 5.7e-13 | 0 | 0–1e-3 | yes | structural |
| physiology | Healthy serum bile acid (µmol/L) | 3.08 | < 10 | 1–8 | yes | lit |
| physiology | Healthy total bilirubin (mg/dL) | 0.49 | 0.3–1.0 | 0.3–1.0 | yes | lit |
| physiology | Healthy pruritus | 0.001 | 0 | 0–0.1 | yes | structural |
| physiology | Healthy enterohepatic share of hepatocyte input | 0.97 | ~0.95–0.98 | 0.93–0.99 | yes | lit |
| natural history | GALA native liver survival 10 y (%) | 52.4 | 54.4 | 48–61 | yes | cal |
| natural history | GALA native liver survival 18 y (%) | 43.4 | 40.3 | 34–47 | yes | cal |
| natural history | GALA adverse liver event by 10 y (%) | 53.6 | 51.5 | 45–58 | yes | cal |
| natural history | GALA adverse liver event by 18 y (%) | 63.0 | 66.0 | 59–73 | yes | cal |
| natural history | GALA LT HR, TB 5–10 vs <5 at 6–12 mo | 3.93 | 4.8 (2.4–9.7) | 2.4–9.7 | yes | cal |
| natural history | GALA LT HR, TB ≥10 vs <5 | 14.3 | 15.6 (8.7–28.2) | 8.7–28.2 | yes | cal |
| natural history | GALA CEPH HR, TB 5–10 vs <5 | 2.40 | 4.1 (1.6–10.8) | 1.6–10.8 | yes | pred |
| natural history | GALA CEPH HR, TB ≥10 vs <5 | 7.09 | 8.0 (3.4–18.4) | 3.4–18.4 | yes | pred |
| natural history | GALA NLS at 18 y if TB <5 at 6–12 mo (%) | 77.2 | 79 | 70–88 | yes | pred |
| natural history | ChiLDReN median bilirubin <1 y (mg/dL) | 6.99 | 6.9 | 4.5–9.5 | yes | cal |
| natural history | ChiLDReN median bilirubin ≥13 y, native liver | 1.24 | 1.3 | 0.8–2.5 | yes | cal |
| natural history | ChiLDReN median GGT <1 y (U/L) | 529 | 612 | 400–850 | yes | cal |
| natural history | ChiLDReN median GGT ≥13 y (U/L) | 236 | 268 | 150–400 | yes | pred |
| natural history | ChiLDReN mean height z, ages 2–15 | −1.38 | < −1.0 | −2.2 to −1.0 | yes | pred |
| natural history | ChiLDReN height z per +10 mg/dL bilirubin | −0.27 | −0.10 | −0.5 to −0.03 | yes | pred |
| natural history | GALA r(sBA, bilirubin) | 0.30 | 0.47 | 0.30–0.65 | yes | pred |
| natural history | Perez: first-year sBA >102 vs ≤102, ratio of cumulative hazards at 7 y | 2.06 | 2.2 (67.2 vs 83.5 %) | 1.5–3.2 | yes | cal |
| ASSERT | Baseline sBA, virtual trial population | 234 | 237 / 246 | 180–300 | yes | pred |
| ASSERT | Odevixibat sBA change wk 20–24 (µmol/L) | −92 | −90 (−133 to −48) | | yes | cal |
| ASSERT | Placebo sBA change | −4 | +22 (−35 to 80) | | yes | pred |
| ASSERT | sBA difference | −88 | −113 (−179 to −47) | | yes | cal |
| ASSERT | Baseline itch | 2.70 | 2.8 / 3.0 | 2.4–3.3 | yes | pred |
| ASSERT | Odevixibat itch change wk 21–24 | −1.63 | −1.7 (−2.0 to −1.3) | | yes | cal |
| ASSERT | Placebo itch change | −0.84 | −0.8 (−1.3 to −0.3) | | yes | cal |
| ASSERT | Itch difference | −0.80 | −0.9 (−1.4 to −0.3) | | yes | cal |
| ICONIC | Maralixibat sBA change to wk 48 | −93 | −96 (−162 to −31) | | yes | pred |
| ICONIC | Maralixibat pruritus change to wk 48 | −1.69 | −1.6 (−2.1 to −1.1) | | yes | pred |
| ICONIC | RWD: sBA rise on switch to placebo (wk 18–22) | +79 | +94 (23 to 164) | | yes | pred |
| ICONIC | RWD: pruritus rise on switch to placebo | +0.71 | +1.7 (1.2 to 2.2) | | **no** | pred |
| ICONIC | RWD: sBA difference | −81 | −117 (−232 to −2) | | yes | pred |
| ITCH | Maralixibat 140 + 280 µg/kg/d vs placebo, ItchRO wk 13 | −0.57 | −0.47 (−1.14 to 0.20) | | yes | pred |
| ITCH | Maralixibat 70 µg/kg/d vs placebo | −0.21 | −0.89 (−1.70 to −0.08) | | yes | pred |
| EFS | Maralixibat 6 y vs natural history, EFS HR | 0.77 | 0.305 (0.189–0.491) | | **no** | pred |
| PEBD | Bilirubin change 12–24 mo (mg/dL) | −0.43 | no significant fall | −1.5 to 1.0 | yes | pred |
| PEBD | Cholesterol change (%) | −19 | −34 | −50 to −18 | yes | pred |
| PEBD | ALT change (%) | −25 | +43 | 10–80 | **no** | pred |
| PEBD | Severe pruritus after surgery (%) | 6 | 9 (from 100) | 0–25 | yes | pred |
| pharmacology | Odevixibat bilirubin change, typical patient | 0.00 | no change | −0.3 to 0.3 | yes | pred |
| pharmacology | ASSERT drug arm C4 fold-change | 1.14 | > 1 | 1.1–4 | yes | pred |
| pharmacology | Cholestyramine vs odevixibat, fat absorption | −0.05 | sequestrant lowers micellar BA | −0.5 to −0.02 | yes | assumption |

Sources: Vandriel 2023 (GALA, PMID 36036223), Kamath 2020 (ChiLDReN, PMID 33313463), Perez 2025 (PMID 41250932), Ovchinsky 2024 (ASSERT, PMID 38670135), Gonzales 2021 (ICONIC, PMID 34755627), Shneider 2018 (ITCH, PMID 30288474), Hansen 2024 (PMID 38146932), Wang 2017 (PMID 28027587). All numbers above were checked against the PubMed abstracts.

## 5. Misses and limitations

**Misses (3).**
1. **Maralixibat vs GALA event-free survival: HR 0.77 vs 0.305.** The same virtual patients, treated for 6 years (380 µg/kg once daily, then twice daily) or not, differ by 23 % in event rate. In the model the drug lowers sBA and itch, which lowers the itch-driven and sBA-dependent hazards, but it does not change bilirubin or duct capacity, and GALA's strongest predictor is bilirubin. The published comparison is non-randomised (index time chosen by maximum likelihood, sBA not used for alignment, trial participants selected for persistence). A model fitted to GALA's own risk gradients cannot reproduce it without a bile-acid-independent drug benefit. v1 reached the same conclusion by a different route (its Axis 4); this conclusion stands.
2. **ICONIC withdrawal: pruritus rose 1.7 points in 4 weeks; the model gives 0.71.** The model's sBA rebound is close (+79 vs +94). A 1.7-point rebound is larger than the placebo-controlled drug effect in ASSERT (−0.9) or the ITCH trial (−0.47), so it cannot come from the drug-attributable itch component alone. The model has no withdrawal-specific expectation effect.
3. **PEBD: ALT rose 43 % in ALGS (182 → 260 U/L); the model gives −25 %.** In the model, diverting bile lowers hepatocyte bile acid and therefore ALT. Wang 2017 did not explain the rise; the model contains no mechanism for it.

**Weak passes.** CEPH HR for TB 5–10 (2.4 vs 4.1); ChiLDReN GGT <1 y (529 vs 612); r(sBA, TB) 0.30 vs 0.47; height z per 10 mg/dL bilirubin −0.27 vs −0.10; placebo sBA −4 vs +22 (within its CI, but the model has no 24-week drift); ITCH 70 µg/kg/d −0.21 vs −0.89 (the observed dose-response was not monotonic).

**Limitations.**
- DPR, duct capacity and the exponents 3 (BA) and 1.5 (bilirubin) are not measured. They are a parameterisation fitted to bilirubin and response data. No serial-biopsy DPR series exists.
- ASBT blockade (time-averaged 0.21 for odevixibat 120 µg/kg/d, 0.17 for maralixibat 380 µg/kg/d, 0.30 twice daily) is fitted to ASSERT. It is not separately identifiable from the synthesis reserve or duct capacity with the published data.
- Renal bile-acid clearance carries most of the between-patient sBA spread and is fitted, not measured.
- The itch law, the autotaxin arm and the 0.8-point placebo/observer effect are fitted to ASSERT; they are not a pruritus mechanism.
- Hazards are functions of bilirubin, sBA, itch and fibrosis fitted to GALA. Transplant indications are not modelled individually. Cardiac and vascular mortality are not calibrated.
- Not modelled: cardiac, renal and vascular disease (beyond a background hazard), hepatocellular carcinoma, post-transplant course, diarrhoea from colonic bile acid, ileal exclusion, newer agents.
- The systemic drug concentration is illustrative; neither label gives usable paediatric plasma PK in the abstract.

## 6. Map changes
- Title block rewritten: v1's "Φ_EHC is the central quantity, calibrated to MRX-vs-GALA EFS" replaced by the v2 duct-capacity constraint and the sources actually used.
- Corrected labels: JAG1/NOTCH2 frequencies (ChiLDReN 91 % / 4 %); duct capacity ∝ DPR³ (was k·DPR); basal synthesis 12 µmol/kg/d (was "~5 µmol/kg/h"); synthesis reserve 3×; ileal reabsorption 0.97; faecal + urinary = synthesis; renal excretion is the main exit in a duct-limited liver; ASSERT baseline sBA; unverifiable transplant survival numbers removed; itch law; hazard definitions.
- PEBD is now drawn as diverting bile before the gut (tee to the duodenal micellar window, plus external loss) instead of inhibiting ASBT. Rifampicin → renal BA excretion added.
- The liver hazard is driven by bilirubin and sBA, and the QoL hazard by itch (the cumulative-BA_HEP edge was removed).
- Cluster 22 now lists the 34 ODE states and the calibration findings, including the EFS miss, in place of v1's inconsistent "contradiction" numbers.
- Result: 185 nodes, 22 clusters, 257 edges; re-rendered to SVG and 150 dpi PNG.

## 7. Reproduce

```bash
Rscript alagille-syndrome/algs_mrgsolve_model.R            # checks, scenarios, calibration (~90 s)
python3 scripts/validate_refs.py alagille-syndrome/algs_references.md
dot -Tsvg alagille-syndrome/algs_qsp_model.dot -o alagille-syndrome/algs_qsp_model.svg
dot -Tpng -Gdpi=150 alagille-syndrome/algs_qsp_model.dot -o alagille-syndrome/algs_qsp_model.png
R -e 'shiny::runApp("alagille-syndrome/algs_shiny_app.R")'
```
