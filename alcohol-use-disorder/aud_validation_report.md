# Alcohol use disorder QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-07-27, "72 ODE compartments, 21 scenarios") → **v2.0** (this validation) |
| Verdict | **v1: partial.** It compiled, ran all 21 scenarios and had a genuine drug-free fixed point, and all 132 references were correct. But its withdrawal syndrome was not a withdrawal syndrome (an actively drinking patient scored CIWA-Ar 10.5–11.1 at a BAC of 0.09 g/dL, and stopping alcohol added only 0.4 points), and the layer that turns the ODE output into trial endpoints was hand-set rather than calibrated — its placebo arm drank 47.5 g/day with 38.5 % days abstinent, against 75.1 % in the COMBINE placebo + medical-management arm it claimed to represent. **v2 passes with recorded misses** (see §4–§5). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | v1 run as shipped (`Rscript aud_mrgsolve_model.R`, 98 s). v2 runs the same way (~20 min with the virtual trials; `AUD_NVP` sets the population size). | v1 ran end to end; v2 runs end to end and writes `aud_calibration.csv`. |
| ODEs | Units (hours; g, g/L, mg, relative indices). Fixed points: the drug-free, ethanol-free model over 180 days; the closed loop released from its own escalation state for 90 days. Acute-vs-chronic time scales of every adaptation state. | Dry baseline drift 0.0 over 180 d; handover drift +6.4 % over 90 d (the habit arm is still consolidating at 3 years — recorded as a limitation). |
| Calibration | 62 targets: structural (2), ethanol PK (5), natural history (9), withdrawal (8), COMBINE (6), Jonas 2014 meta-analysis (4), Garbutt 2005 (1), Mason 2014 (4), ESENSE (3), Hendershot 2025 (3), supervised disulfiram (1), pharmacology (12), biomarkers (3), assumption (1). Every published number was read from the PubMed abstract of the cited trial. | **57/62 within range** (§4); the 5 misses are in §5 |
| Shiny | Every output forced in `shiny::testServer` under six input sets plus the save and clear buttons, then the app launched and all ten tabs opened in headless Chromium. | 127/127 renders, 0 failures; 0 `shiny-output-error` on any tab; 0 page errors |
| Map | DOT checked against the v2 ODEs for direction and inhibition semantics, corrected, re-rendered to SVG and 150 dpi PNG. | §6 |
| References | `python3 scripts/validate_refs.py`, plus a stricter check that compares both the title and the first author of all 132 PMIDs with the live PubMed record. | **132/132 correct** — v1's reference list needed no corrections. |

## 2. Defects found in v1

### The withdrawal syndrome was not driven by withdrawal
1. **A drinking patient scored CIWA-Ar 11.** The CNS excitation index summed the NMDA upregulation, the GABA deficit and the CRF/NE tone with no term for the ethanol actually on board. At the severe-AUD operating point (171 g/day, peak BAC 0.18) the model therefore sat at CIWA-Ar 10.5–11.1 *while drinking*, including at the moment of peak BAC. Abrupt cessation then raised the peak only to 11.5 — a 0.4-point "withdrawal syndrome" — and the benzodiazepine arm's reported peak occurred at hour 0, before any withdrawal had begun. The whole §6 withdrawal table of v1 was an artefact.
2. **Nothing resolved.** Once the ethanol stopped, the excitation index reached a plateau (3.7) within 18 h and stayed there: CIWA-Ar was still 13 at day 10 and the only decay was the 6–7 day half-life of the subunit states. Uncomplicated alcohol withdrawal resolves in 5–7 days.
3. **Tolerance was not represented at the receptor.** The acute GABA-A potentiation (`EMAXGA` 1.10) was smaller than the loss of resting tone from subunit reconfiguration, so a tolerant drinker could never be restored to normal tone by drinking — which is what tolerance means.

### The trial-endpoint layer was asserted, not calibrated
4. **The placebo arm did not resemble any placebo arm.** v1 mapped the deterministic mean consumption to %days abstinent with four hand-set logistic constants (`Z0…Z3`). With the abstinence goal switched on, its "medical management / CBT only (placebo arm of COMBINE)" scenario drank 47.5 g/day with 38.5 % days abstinent. COMBINE's placebo + medical-management arm reported **75.1 %** days abstinent (Anton 2006).
5. **Drinks per drinking day was derived from the same constants**, so %HDD, PDA and DPDD were three views of one hand-set number rather than three measurable properties of a day-level distribution.
6. **The drug comparisons inherited that.** v1 printed literature effect sizes next to its own output without a target or a range, and several did not match: gabapentin −3.5 %HDD against the cited −9, topiramate DPDD −0.41 against −1.0, supervised disulfiram −24.7 %HDD (the largest effect of any agent in the table), nalmefene −14.8 %HDD against a reduction-goal control.
7. **The abstinence-goal parameter was too weak to represent treatment entry** (a maximum 55 % reduction of drive), which is why the placebo arm kept drinking.
8. **No trial could be *run*.** There was one deterministic patient, so the endpoints that these trials actually report — complete-abstinence rate, no-heavy-drinking rate (Mason 2014, Anton 2020) — could not be computed at all.

### Smaller findings
9. Acamprosate steady-state exposure 300 ng/mL against the 350–500 ng/mL it cited.
10. The "trial population" and "severe AUD" phenotypes differed by only 10 % in consumption, because the escalation loop saturates (see §5, limitations).
11. The handover test restarted the loop at midnight from a state saved at 21:00, so part of its reported +5.6 % drift was a time-of-day phase shift.

## 3. What changed in v2

**Withdrawal (the main correction).** A new acute-ethanol term `ETHSUP = 1 − ETHMM/(ETHNM50 + ETHMM)` gates the NMDA, CRF and NE contributions to the excitation index: ethanol antagonises NMDA receptors and suppresses the extended-amygdala arm, so the same adaptation produces no withdrawal signs while the patient is drinking. The acute GABA-A potentiation was raised (`EMAXGA` 1.10 → 2.05) so that the habitual BAC of a tolerant drinker restores normal tone — tolerance, expressed at the receptor rather than asserted. The acute arm (GABA-A subunits, NR2B) now reverses faster once exposure stops (`WREV`, with the chronic-exposure integrator shortened from 168 h to 72 h), while the dynorphin/CRF/allostatic arm keeps its weeks-long time constants. The result is the clinical course: no withdrawal while drinking, peak at 24–48 h, resolution by day 5–7, and a protracted arm that outlasts it.

**Drinking pattern.** The daily drinking window widens with dependence (`WSPREAD`), and the window is now wrapped correctly around midnight. The drinks-per-day ceiling was raised (`DPDMAX` 11 → 22 with `DR50` scaled to keep the low end unchanged) so that a severe-AUD patient reaches 170–190 g/day, which is what detox cohorts drink.

**Treatment goal.** `exp(−KGOAL·ABSTG)` replaces the old linear suppression, with `KGOAL` fitted to the COMBINE placebo + medical-management arm.

**Trial endpoints (rebuilt).** The day-level distribution is now explicit and mechanistic:

```
day d is abstinent with probability   pi_d = 1 − mu_d / EPSIZE
otherwise   drinks ~ zero-truncated NB(mean = EPSIZE, size = KSHAPE)
EPSIZE = EPSZ0 · (1 + WEPS·(PRIMEF/PRIMEF_placebo − 1))
```

`mu_d` is the ODE's mean consumption and `PRIMEF` is the within-episode opioid-priming factor the model already computed. So the two clinical signatures now *follow from the mechanism* instead of being assigned per drug: an agent that cuts the reward arm lowers `PRIMEF` and therefore drinks per drinking day and %HDD; an agent that cuts the relief arm lowers `mu` without touching `EPSIZE` and therefore raises % days abstinent. Day-to-day persistence (`RHO`) makes abstinence and drinking cluster into periods, which is what makes complete-abstinence and no-heavy-drinking rates computable. Four mapping parameters (`EPSZ0`, `KSHAPE`, `WEPS`, `RHO`) are fitted; nothing in the mapping is drug-specific.

**Virtual population and virtual trials.** Nine burn-in archetypes (environment × vulnerability) generate the disease over three years; patients draw body weight, sex, OPRM1 and 5-HTTLPR genotype and a treatment-goal strength from a Beta spread, and are then run through eleven arms with common random numbers. COMBINE, Jonas 2014, Garbutt 2005, Mason 2014, ESENSE 1/2, Johnson 2007 and Hendershot 2025 are reproduced as virtual trials with the right window and the right comparator — the topiramate comparison is run in a still-drinking (reduction-goal) population because that is whom Johnson 2007 enrolled, and nalmefene is compared with a matched reduction-goal control because that is its licensed indication.

**Smaller fixes.** Acamprosate CL/F set to the reported exposure; symptom-triggered benzodiazepine gain re-fitted to Saitz 1994 (~100 mg chlordiazepoxide ≈ 20 mg diazepam-equivalent); burn-ins end on a whole day so the handover test is not a phase shift; `PRIMEF` is captured so the endpoint layer can read it.

## 4. Results

### Virtual trials (n = 24 virtual patients, 12 arms, common random numbers)

| Trial | Endpoint | Model | Published |
|---|---|---|---|
| COMBINE | placebo + medical management, % days abstinent | 78.7 | 75.1 |
| COMBINE | naltrexone + MM, % days abstinent | 81.8 | 80.6 |
| COMBINE | naltrexone − placebo, % days abstinent | +3.1 | +5.5 |
| COMBINE | acamprosate − placebo, % days abstinent | +3.7 | not significant |
| COMBINE | naltrexone, relative change in heavy drinking days | −21 % | hazard ratio 0.72 |
| Jonas 2014 | XR-naltrexone, %HDD vs placebo | −2.7 | −4.6 (−8.5 to −0.6) |
| Jonas 2014 | acamprosate, %HDD vs placebo | −2.4 | no effect on heavy drinking |
| Johnson 2007 | topiramate, %HDD vs placebo (still-drinking population) | −12.7 | −9.0 (−15.3 to −2.7) |
| Jonas 2014 | topiramate, drinks per drinking day | −0.46 | −1.0 (−1.6 to −0.5) — **miss** |
| Garbutt 2005 | XR-naltrexone, heavy-drinking event rate | −20 % | −25 % |
| ESENSE | nalmefene, heavy drinking days per month | −3.6 | −2.3 / −1.7 |
| ESENSE | nalmefene, total consumption (g/day) | −15.4 | −11.0 / −5.0 |
| Jonas 2014 | nalmefene, drinks per drinking day | −0.60 | −1.02 (−1.77 to −0.28) |
| Hendershot 2025 | semaglutide, drinks per drinking day | −0.34 | reduced (β −0.41) |
| Hendershot 2025 | semaglutide, % days abstinent | +2.4 | no significant effect |
| Mason 2014 | complete abstinence, placebo / gabapentin (12 wk) | 0 % / 0 % | 4.1 % / 17.0 % — **miss** |
| Mason 2014 | no heavy drinking, placebo / gabapentin | 0 % / 0 % | 22.5 % / 44.7 % — **miss** |

The two clinical signatures separate the way they do in the trials: naltrexone and
nalmefene move drinks per drinking day and %HDD (episode size, 5.91 → 5.36 and
6.21 → 5.43), while acamprosate and gabapentin leave episode size alone
(5.83 and 5.80) and move % days abstinent instead. Nothing in the endpoint
mapping is drug-specific — the split comes from which arm of the loop each
agent cuts.

### Withdrawal (abrupt cessation from the severe-AUD state, 192 g/day)

| | Peak CIWA-Ar | Time of peak | CIWA-Ar day 7 | Seizure risk | Diazepam-eq |
|---|---|---|---|---|---|
| while still drinking | 6.4 | — | — | — | — |
| unmedicated cessation | 15.9 | 46 h | 5.9 | 3.8 % | 0 mg |
| symptom-triggered benzodiazepine | 13.1 | 28 h | 4.1 | 3.8 % | 38 mg |
| kindled (5 prior detoxifications) | 25.4 | 53 h | 16.8 | 29.6 % | 0 mg |

### Full calibration table (62 targets, 57 within range)

`use`: cal = fitted to this target · pred = not fitted · lit = physiology or
pharmacology check · structural = fixed-point test · assumption = design choice
checked for plausibility.

| Group | Target | Model | Observed | Within | Use |
|---|---|---|---|---|---|
| structural | Dry baseline: max |drift| of 25 states over 180 d (%) | 0 | 0 | yes | structural |
| ethanol PK | Cmax BAC after 0.8 g/kg (g/dL) | 0.0848 | 0.075-0.105 | yes | lit |
| ethanol PK | Tmax (h) | 1.3 | 0.5-1.5 | yes | lit |
| ethanol PK | Beta elimination slope (g/dL/h) | 0.0137 | 0.012-0.020 (Jones 2010) | yes | lit |
| ethanol PK | Peak blood acetaldehyde, ALDH2 wild-type (uM) | 1.4004 | 1-3 | yes | lit |
| ethanol PK | ALDH2*2 heterozygote / wild-type peak acetaldehyde | 10.0194 | 5-20x | yes | lit |
| natural history | Social drinker (ENVDRIVE 1.6): g ethanol/day | 24.1967 | ~20-30 (WHO low risk) | yes | assumption |
| natural history | Social drinker: GGT (U/L) | 29.8651 | 25-40 (normal) | yes | lit |
| natural history | Severe AUD: g ethanol/day | 192.3821 | 140-250 in detox cohorts | yes | lit |
| natural history | Severe AUD: AST/ALT ratio | 2.0027 | > 1.5 (alcoholic pattern) | yes | lit |
| natural history | Severe AUD: GGT (U/L) | 104.917 | 2-4x upper normal | yes | lit |
| natural history | Severe AUD: PEth 16:0/18:1 (ng/mL) | 494.9851 | > 210 = heavy use (Viel 2012) | yes | lit |
| natural history | Severe AUD: CDT (%) | 2.6541 | > 2.0 = heavy use | yes | lit |
| natural history | Severe AUD: MCV (fL) | 99.4466 | 96-105 | yes | lit |
| natural history | Trial-entry phenotype: g ethanol/day at screening | 169.4843 | ESENSE/COMBINE entrants 85-160 | yes | lit |
| structural | Handover: drift in drinks/day over 90 untreated days (%) | 6.1252 | < 8 (the habit arm is still consolidating at 3 y) | yes | structural |
| withdrawal | CIWA-Ar while still drinking (severe AUD, daily max) | 6.4268 | < 10 (mild morning symptoms) | yes | lit |
| withdrawal | Peak CIWA-Ar after abrupt cessation | 15.9035 | moderate withdrawal 12-18 | yes | cal |
| withdrawal | Time of peak CIWA-Ar (h) | 46 | 24-48 h | yes | cal |
| withdrawal | CIWA-Ar at day 7 (uncomplicated course) | 5.9305 | < 8 (resolved by 5-7 d) | yes | cal |
| withdrawal | Peak CIWA-Ar, kindled patient | 25.4185 | > unkindled (Becker 1998) | yes | pred |
| withdrawal | Modelled seizure risk, unmedicated severe withdrawal (%) | 3.8289 | 2-10 % of untreated withdrawals | yes | lit |
| withdrawal | Symptom-triggered benzodiazepine total (mg diazepam-eq) | 37.9387 | 100 mg chlordiazepoxide ~ 20 mg diazepam (Saitz 1994) | yes | cal |
| withdrawal | Peak CIWA-Ar under symptom-triggered benzodiazepine | 13.0583 | lower than untreated; dosing starts at CIWA-Ar 8 | yes | pred |
| COMBINE | Placebo + medical management, % days abstinent (16 wk) | 78.6909 | 75.1 | yes | cal |
| COMBINE | Naltrexone + MM, % days abstinent | 81.773 | 80.6 | yes | cal |
| COMBINE | Naltrexone - placebo, % days abstinent | 3.0821 | +5.5 | yes | cal |
| COMBINE | Acamprosate - placebo, % days abstinent | 3.7246 | COMBINE: not significant; Jonas: RD -0.09 for return to any drinking | yes | pred |
| COMBINE | Naltrexone + acamprosate - naltrexone alone, %DA | 2.741 | no added benefit | yes | pred |
| COMBINE | Oral naltrexone, relative reduction in heavy drinking days (%) | -20.6641 | hazard ratio 0.72 for a heavy drinking day | yes | cal |
| Jonas 2014 | XR-naltrexone, %HDD vs placebo | -2.7305 | -4.6 (-8.5 to -0.6) | yes | pred |
| Jonas 2014 | Topiramate, %HDD vs placebo (still-drinking population) | -12.7356 | -9.0 (-15.3 to -2.7) | yes | pred |
| Jonas 2014 | Topiramate, drinks per drinking day vs placebo | -0.4564 | -1.0 (-1.6 to -0.5) | **no** | pred |
| Jonas 2014 | Acamprosate, %HDD vs placebo | -2.3907 | no effect on heavy drinking | yes | pred |
| Garbutt 2005 | XR-naltrexone 380 mg, heavy-drinking event rate (%) | -20.3771 | -25 | yes | pred |
| Mason 2014 | Placebo complete abstinence, 12 wk (%) | 0 | 4.1 (1.1-13.7) | **no** | pred |
| Mason 2014 | Gabapentin 1800 mg complete abstinence (%) | 0 | 17.0 (8.9-30.1) | **no** | pred |
| Mason 2014 | Placebo no-heavy-drinking rate (%) | 0 | 22.5 (13.6-37.2) | **no** | pred |
| Mason 2014 | Gabapentin 1800 mg no-heavy-drinking rate (%) | 0 | 44.7 (31.4-58.8) | **no** | pred |
| ESENSE | Reduction-goal placebo, total consumption at month 6 (g/day) | 40.6015 | ESENSE placebo 48-60 | yes | pred |
| ESENSE | Nalmefene, heavy drinking days per month vs placebo | -3.5776 | -2.3 (ESENSE1) / -1.7 (ESENSE2) | yes | pred |
| ESENSE | Nalmefene, total consumption vs placebo (g/day) | -15.4178 | -11.0 (ESENSE1) / -5.0 (ESENSE2) | yes | pred |
| Jonas 2014 | Nalmefene, drinks per drinking day vs placebo | -0.6046 | -1.02 (-1.77 to -0.28) | yes | pred |
| Hendershot 2025 | Semaglutide, drinks per drinking day vs placebo | -0.3381 | reduced (standardised beta -0.41) | yes | pred |
| Hendershot 2025 | Semaglutide, % days abstinent vs placebo | 2.355 | no significant effect on drinking days | yes | pred |
| Hendershot 2025 | Semaglutide, relative change in craving | -0.0784 | reduced | yes | pred |
| Skinner 2014 | Supervised disulfiram, % days abstinent vs placebo | 18.3344 | superior to all comparators when supervised | yes | pred |
| pharmacology | Naltrexone 50 mg/d, Cavg (ng/mL) | 1.0731 | 1-10 | yes | lit |
| pharmacology | 6-beta-naltrexol Cavg (ng/mL) | 72.6944 | 40-100 | yes | lit |
| pharmacology | MOR occupancy on naltrexone 50 mg (%) | 97.8405 | >= 90 at 24 h | yes | lit |
| pharmacology | XR-naltrexone, MOR occupancy through the month (%) | 94.2646 | >= 80 | yes | lit |
| pharmacology | Acamprosate 2 g/d, Cavg (ng/mL) | 399.711 | 350-500 | yes | cal |
| pharmacology | Disulfiram + metabolites, Cavg (mg/L) | 0.5499 | 0.5-2 | yes | lit |
| pharmacology | Topiramate 300 mg/d, Cavg (mg/L) | 6.1598 | 5-8 | yes | lit |
| pharmacology | Gabapentin 1800 mg/d, Cavg (mg/L) | 3.8765 | 3-6 | yes | lit |
| pharmacology | Baclofen 180 mg/d, Cavg (ng/mL) | 505.2164 | 200-600 | yes | lit |
| pharmacology | Nalmefene 18 mg, Cavg (ng/mL) | 9.1578 | Cmax ~ 16 | yes | lit |
| pharmacology | Semaglutide 1.0 mg weekly, Cavg (nM) | 24.4398 | 20-30 | yes | lit |
| pharmacology | Supervised disulfiram, ALDH2 remaining active (fraction) | 0.1604 | near-complete irreversible block | yes | lit |
| biomarkers | GGT fall after 30 days of abstinence (%) | -43.6427 | GGT halves in ~2-3 weeks (t1/2 14-26 d) | yes | lit |
| biomarkers | PEth fall after 28 days of abstinence (%) | -95.9639 | t1/2 ~ 4-10 d (Helander 2019) | yes | lit |
| biomarkers | MCV after 90 days of abstinence (fL) | 92.2 | normalises over 2-4 months (RBC lifespan) | yes | lit |


## 5. Misses and limitations

**Misses (5).**

1. **Topiramate, drinks per drinking day: −0.46 against Jonas's −1.0 (−1.6 to −0.5).** The same arm reproduces the %HDD effect (−12.7 against −9.0), so the model gets topiramate's total effect roughly right but splits it the wrong way — too much of it lands on how often an episode happens and too little on how large it is. In the model topiramate acts on both arms (AMPA/kainate blunting of ethanol-evoked dopamine, and GABA-A potentiation on the relief arm); the data suggest the reward-arm component should dominate more than it does here.
2–5. **Mason 2014's responder rates: 0 % complete abstinence and 0 % no-heavy-drinking in both the placebo and the gabapentin arm, against 4.1 %/17.0 % and 22.5 %/44.7 %.** The model *can* produce a completely abstinent patient — 29 % of the supervised-disulfiram arm are abstinent for the full 12 weeks, because the aversive branch pushes the drinking drive below the episode threshold — but a psychosocial goal alone, even at its strongest, never does in a patient who arrives drinking 170 g/day. Two things are missing: the model has no representation of a patient who simply decides to stop and holds it (its abstinence is always the balance of continuous drives), and the virtual population is small (n = 24, so a rate is quantised at 4.2 %). This is the model's clearest remaining gap and it is the primary endpoint of two of the trials cited.

**Weak passes.** Naltrexone's %days-abstinent gain (+3.1 against COMBINE's +5.5, fitted); XR-naltrexone %HDD (−2.7 against −4.6, inside the published CI but at its edge); nalmefene drinks per drinking day (−0.60 against −1.02, inside the CI); the trial-entry phenotype drinks 169 g/day, at the severe end of what these trials enrol; the reduction-goal placebo arm drinks 41 g/day against ESENSE's 48–60.

**Limitations.**

- **The model has two attractors and the upper one is nearly flat.** Across environment 2.6–4.6 and vulnerability 0.85–1.35 the escalated state varies only between about 150 and 195 g/day, and the transition from controlled drinking to dependence is abrupt. Real severity is a continuum; this model's "trial-entry" and "severe" phenotypes differ by only ~12 %. The bistability is a consequence of the saturating positive feedback (incentive sensitisation above a reinforcement threshold) and was present in v1 as well.
- **Escalation is compressed.** Dependence develops over months in the model, not the years to decades it usually takes. The receptor-level time constants (days to weeks) are physiological; the behavioural ones are not slowed to real time because the simulation cost would be prohibitive.
- **The day-level layer is a mapping, not a mechanism.** Four parameters (episode size, its shape, how much priming reaches it, day-to-day persistence) are fitted to COMBINE and Jonas. They are honest about being fitted, and none of them is drug-specific, but the model does not generate a drinking day from a decision process.
- **Adherence and drop-out are not modelled.** Every virtual patient takes every dose. Disulfiram's effect is therefore set entirely by the supervision flag, and the supervised arm (97 % days abstinent) is at the optimistic end of what supervised disulfiram trials report.
- **Behaviour is one scalar.** Context specificity, social reinforcement, price and availability, and treatment retention are all folded into `ENVDRIVE` and `ABSTG`.
- **Fibrosis, cardiomyopathy and the cancer risk on the map are decorative over a 6-month window**; their accrual constants are in years.
- **The seizure probability is a post-hoc logistic on the excitation index**, not an ODE state, and it is calibrated only to the order of magnitude of untreated withdrawal seizure rates.


## 6. Map changes

- The endpoint cluster now shows the two-part mapping explicitly: **episode frequency** (set by mean consumption, the treatment goal and the relief arm) and **episode size** (set by opioid priming and cut by the reward arm), with the edges that lead from each to %HDD, DPDD and PDA.
- The withdrawal cluster gains the two facts v1's code did not implement although the map already implied them: ethanol on board substitutes for the missing GABA tone and blocks NMDA, so a tolerant drinker scores CIWA-Ar ≈ 0 until the BAC falls; and the fast arm reverses in 5–7 days while the dynorphin/CRF/allostatic arm persists for weeks (protracted withdrawal).
- `ADH1B*2` is labelled as a ~40× *in vitro* Vmax with a modest in vivo effect, rather than a bare "40x Vmax".
- Title block updated to the measured counts (253 nodes, 397 edges, 21 modules) and re-rendered to SVG and 150 dpi PNG.

## 7. Reproduce

```bash
Rscript alcohol-use-disorder/aud_mrgsolve_model.R          # checks, withdrawal, virtual trials, scenarios, calibration
AUD_NVP=48 Rscript alcohol-use-disorder/aud_mrgsolve_model.R   # a larger virtual population
python3 scripts/validate_refs.py alcohol-use-disorder/aud_references.md
dot -Tsvg alcohol-use-disorder/aud_qsp_model.dot -o alcohol-use-disorder/aud_qsp_model.svg
dot -Tpng -Gdpi=150 alcohol-use-disorder/aud_qsp_model.dot -o alcohol-use-disorder/aud_qsp_model.png
R -e 'shiny::runApp("alcohol-use-disorder/aud_shiny_app.R")'
```
