# Alcohol use disorder QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-07-27, "72 ODE compartments, 20 scenarios") → **v2.0** (this validation, 74 ODE states, hours) |
| Verdict | **v1: partial.** It compiled, ran end to end, its drug-free baseline was an exact fixed point and all 132 PMIDs resolved to the cited titles — but its withdrawal physiology was wrong in a way that invalidated every withdrawal result, and its calibration was a printed list of literature effect sizes next to model numbers with no pass/fail. **v2 passes with one recorded miss:** 57 of 58 calibration targets fall within range; §5 lists the miss. |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | v1 run as shipped (`Rscript aud_mrgsolve_model.R`, 2 min). v2 runs the same way (~9 min): dry baseline, ethanol challenge, 3-year disease generation, handover test, 21 scenarios, withdrawal, 6-month endpoints, biomarkers, drug exposure, 58-target calibration, `aud_calibration.csv`. | v1 ran; v2 runs end to end |
| ODEs | Units (hours; g, g/L, µM, relative indices). Fixed points: 24 drug-free states held for 180 days. Behaviour of the closed loop checked against the clinical course it claims to generate. | drift 0.0000 %; withdrawal defect found and fixed (§2) |
| Calibration | 58 targets from named sources: ethanol PK (5), drug exposure (11), withdrawal (8), six-month trial endpoints (20), biomarkers and organ damage (10), structure and genetics (4). | 57/58 within range |
| Shiny | 18 outputs forced in `shiny::testServer` under 3 input sets plus the save/clear buttons (55 renders). Then launched and all 9 tabs opened in headless Chromium. | 55/55 renders; 0 `shiny-output-error`; 0 page errors |
| Map | DOT checked against the v2 ODEs for direction and inhibition semantics; the three new mechanisms added; re-rendered to SVG and 150 dpi PNG. | 254 nodes, 22 clusters, 410 edges |
| References | `python3 scripts/validate_refs.py alcohol-use-disorder/aud_references.md` plus a separate title/author/year/journal re-fetch; topical relevance read by hand. | **132/132** verified, 0 changed |

## 2. The defect found in v1

**A patient who was still drinking every day carried a CIWA-Ar score of 10.5–11.2 around the clock — including at a blood alcohol concentration of 0.08–0.11 g/dL — and abrupt cessation raised that only to 11.5.** CIWA-Ar ≥ 10 is moderate withdrawal; the score is not meant to be positive in an intoxicated patient, and the whole point of the scale is the rise that follows cessation. Three separate errors produced it:

1. **The NR2B/NMDA term in the excitation index was never masked by ethanol.** `EXC` summed `WNMEXC*NMDA_UP` whether or not there was ethanol in the brain, so the single largest contributor to withdrawal severity was present at peak intoxication. (The glutamate equation did gate its withdrawal term by ethanol — the excitation index did not.)
2. **Acute GABA-A potentiation could not offset chronic tolerance.** With `EMAXGA` 1.10 and `EC50GA` 25 mM, a tolerant patient at 17 mM (≈ 0.08 g/dL) reached a net GABA tone of 0.75, i.e. the model said a dependent drinker is in GABAergic deficit *while drinking*. The subtraction for subunit reconfiguration (0.65 per unit) was larger than anything ethanol could add, so there was no dose at which drinking relieved the withdrawal it was supposed to relieve.
3. **Withdrawal severity was instantaneous.** Every withdrawal state equilibrated in minutes to hours, so there was no difference between the nightly ethanol-free interval of a daily drinker and day 2 of a detoxification. This is why the model had almost no dynamic range: the evening drinker was already at the withdrawal ceiling.

Consequences in v1: the 21-day detoxification scenarios (S04, S05, S20) measured almost nothing — unmedicated cessation peaked 0.4 points above the patient's own drinking baseline; the symptom-triggered benzodiazepine protocol was triggered by a score the patient carried while drinking, giving 19 mg diazepam-equivalent for reasons unrelated to cessation; the seizure-probability read-out sat at 1.7–2.1 % in a drinking patient.

Four smaller findings:

4. **Unsupervised disulfiram was modelled as effective** (Δ%HDD −10.6 vs medical management). Blinded, unsupervised disulfiram is close to null (Fuller 1986); the mechanism of the positive open, supervised trials is supervision. v1 had no way to express "the patient who plans to drink omits the dose".
5. **Nalmefene was dosed every 24 h** although it is licensed and was trialled as-needed, on days the patient expects to drink (roughly half of days in ESENSE1/2) — so the model ran a continuous-dosing regimen and compared it with as-needed trial results.
6. **PEth was about three times too low**: 112 ng/mL at a sustained 78 g/day, where the interpretive cut-off for ≥ 60 g/day is 200 ng/mL (Ulwelling 2018). Acamprosate steady-state exposure was likewise ~15 % below the published range (300 vs 350–500 ng/mL).
7. **The calibration step printed literature values next to model values and left the comparison to the reader.** No target had a range, nothing was marked pass or fail, and nothing was written to a file.

What v1 got right, and v2 keeps: the closed-loop architecture (consumption is an output of the model, not an input), the exact drug-free fixed point, ethanol PK, the two-arm pharmacology, the explicit day-level distribution that maps a deterministic mean onto %HDD / %PDA / DPDD, and the reference list.

## 3. What changed in v2

**New mechanism — withdrawal builds and resolves (2 new ODE states).**
- `WDACC` accrues at `KWDON · dependence · (1 − ethanol occupancy)` and is suppressed by the next drink at `KWDOFF`. A dependent daily drinker tops up before symptoms mature; cessation lets the build-up run to completion.
- `WDRES` follows `WDACC` with a 1.3-day time constant and is subtracted from it, so **acute** withdrawal is self-limiting (resolves over 3–5 days) while the slow adaptations — and therefore the protracted negative-affect state — persist. The excitation index is scaled by `WDFLOOR + (1 − WDFLOOR)·(WDACC − WDRES)`.

**New mechanism — relief drinking spreads the drinking window.** The fraction `FREL` of intake taken around the clock rather than in the evening rises with the physical-dependence index (mean of the GABA-A reconfiguration and NMDA up-regulation states). This is what turns a binge pattern into physical dependence in the model, and it is the reason cessation unmasks anything: the severe phenotype now holds ethanol in the system through the waking day.

**Corrected terms.** Ethanol now masks the NMDA contribution to the excitation index (`EXCMASK` 8 mM, the same constant the glutamate equation uses). `EMAXGA` 1.10 → 1.60 and `EC50GA` 25 → 15 mM, so a tolerant patient at a typical drinking concentration returns to a net GABA tone of ≈ 1.0 and falls to ≈ 0.55 when ethanol is withdrawn. The CIWA transducer was refitted to the new excitation scale (`EC50EXC` 3.40 → 1.18, `HILLEXC` 2.6 → 3.2, `KCIWA` 0.060 → 0.100 /h), the kindling amplification reduced (`WKINDLE` 0.55 → 0.35), and the withdrawal-seizure logit moved from two hard-coded numbers in `$TABLE` to two parameters fitted to the severe and kindled arms.

**Corrected pharmacology.** `DSFCORR` carries selective non-adherence to disulfiram (0.20 unsupervised, 1.0 supervised); nalmefene is dosed every 48 h as-needed; gabapentin gained a within-episode brake (`EGBPINT`, Mason 2014 reports both fewer heavy days and more abstinent days) and topiramate's was raised (`ETPMINT` 0.28 → 0.42, Johnson 2007). `KPETHF` 3.00 → 6.75 and `CDTHR` 0.15 → 0.12 g/L put the two consumption biomarkers on their published interpretive cut-offs; `CLACP` 30.5 → 24.0 L/h puts acamprosate in its published steady-state range (t½ 32 h, within the reported 20–33 h).

**Phenotype anchors are now named and justified.** `ENV_TRL` 4.6 gives an untreated trial-entry patient of 5.4 drinks/day (76 g/day), the COMBINE / Jonas 2014 baseline; `ENV_SEV` 8.0 gives ~100 g/day, an inpatient detoxification population; `ENV_MOD` 2.2 a stable 34 g/day drinker.

**Calibration is now a table.** 58 targets, each with a source and a range, evaluated automatically and written to `aud_calibration.csv`.

## 4. Calibration result — 57/58

| Domain | Within range | Notes |
|---|---|---|
| Ethanol PK | 5/5 | Cmax 0.085 g/dL and Tmax 1.3 h after 0.8 g/kg; elimination 0.0137 g/dL/h; peak acetaldehyde 1.4 µM, ×10 in an ALDH2\*2 heterozygote |
| Drug exposure | 11/11 | naltrexone 1.1 ng/mL and 6-β-naltrexol 73 ng/mL with 98 % MOR occupancy; XR-naltrexone 94 %; acamprosate 382 ng/mL; topiramate 6.2 mg/L; gabapentin 3.9 mg/L; baclofen 512 ng/mL; semaglutide 23 nM; disulfiram leaves 16 % of ALDH2 active |
| Withdrawal | 8/8 | untreated severe cessation peaks at CIWA-Ar 15.6 at 42 h, ≥ 10 for 62 h, 8.0 % seizure risk; kindled 24.2 with a 3.1-fold seizure risk; symptom-triggered benzodiazepines total 23 mg diazepam-equivalent and cut the peak by 26 %; a patient still drinking stays below 10 |
| Six-month trial endpoints | 19/20 | naltrexone −7.0 %HDD / −0.55 DPDD / +8.0 %PDA; XR-naltrexone −6.8 %HDD; acamprosate −3.3 %HDD with +8.9 %PDA; the combination +12.5 %PDA; topiramate −10.0 %HDD / −0.79 DPDD; gabapentin −5.6 %HDD / +10.7 %PDA; supervised disulfiram −25.8 %HDD against −4.4 unsupervised; semaglutide −0.41 DPDD; ondansetron in the 5-HTTLPR LL subtype −5.2 %HDD; an OPRM1 118G carrier gets 1.4× the naltrexone effect |
| Biomarkers and organ damage | 10/10 | PEth 306 ng/mL at 100 g/day and 50 ng/mL in a moderate drinker; GGT 67 U/L; MCV 95.4 fL; CDT 1.73 %; AST/ALT 1.91; steatosis 20 %; thiamine 0.64 |
| Structure and genetics | 4/4 | drug-free drift 0.0000 % over 180 days; handover drift +5.4 % over 90 days; an ALDH2\*2 heterozygote consumes 49 % of the wild-type amount in the same environment |

The dissociation that v1 claimed as its main result survives the recalibration and is now measured against ranges rather than asserted: the µ-opioid arm moves drinks per drinking day and heavy-drinking days (naltrexone −0.55 DPDD, −7.0 %HDD, acamprosate +0.59 DPDD), while the glutamate/negative-affect arm moves days abstinent (acamprosate +8.9, gabapentin +10.7, naltrexone +8.0).

## 5. The miss

**Nalmefene reduces total consumption by 16.9 g/day against its matched reduction-goal control, where ESENSE1 and ESENSE2 support 6–16 g/day.** The companion endpoint — heavy drinking days per month — is inside its range at −3.3 days (target −4.0 to −1.0), so the model has the right endpoint shape with too large a magnitude. The overshoot is a property of the closed loop rather than of the nalmefene parameters: in a reduction-goal patient (`ABSTG` 0.20) the untreated control escalates faster than the abstinence-goal arms, which widens every treated-versus-control difference in that comparison. It was left as a recorded miss rather than tuned away, because the fix would have to be made in the control arm, not in the drug.

Two further limits are not calibration targets but are worth stating: the model is deterministic, so every "percentage of days" endpoint comes from the explicit day-level distribution in the statistical layer rather than from simulated day-to-day variation; and the drinking-goal parameter `ABSTG` is an input, not an outcome, so the model cannot say which patient will choose which goal.

## 5b. Independent second validation on the same day — open item

A second scheduled session validated this model independently on 2026-12-11
(commit `9f000ad`, merged into this history) without seeing this one. It reached
the same central conclusion from the same evidence — an actively drinking patient
carried CIWA-Ar 10.5–11.1 at a BAC of 0.09 and cessation added only 0.4 points —
and fixed it the same way, by gating the NMDA/CRF/NE arm with the ethanol on
board and letting the habitual BAC restore normal GABA tone. Two independent
runs converging on the same defect is the strongest statement this log can make
about it.

That session also raised one finding this report does not close, and it is
recorded here as the open item for the next pass:

**The absolute level of the comparator arm is not calibrated — only the drug
deltas are.** The arm labelled "medical management / CBT only (placebo arm of
COMBINE)" drinks 54 g/day with **38.5 % days abstinent**; the COMBINE placebo +
medical-management arm reported **75.1 %** (Anton 2006). Every delta in §4 is
measured against that arm, so they are differences taken in a patient who is not
the trial's patient. The cause is the day-level mapping: `pi` comes from four
hand-set logistic constants (`Z0…Z3`), so %HDD, %PDA and DPDD are three views of
one assigned number rather than three properties of a distribution.

The other session's replacement works and is in the history: the treatment goal
suppresses drive as `exp(-KGOAL·ABSTG)`, an abstinent day is
`pi_d = 1 − mu_d/EPSIZE`, and the episode size `EPSIZE` is set by the
within-episode opioid priming the model already computes — so naltrexone moves
drinks per drinking day while acamprosate moves days abstinent with no
drug-specific term anywhere in the mapping. Fitted to COMBINE it reproduces the
placebo arm at 78.7 % and the naltrexone arm at 81.8 % against 75.1 % and 80.6 %,
and a 24-patient virtual population across 12 arms then reproduces Jonas 2014,
Garbutt 2005, Johnson 2007, ESENSE 1/2 and Hendershot 2025.

It was **not** merged into this model, and the reason belongs in the record:
grafting that mapping onto this version drops it to 50/61 targets, because
§4's delta ranges were derived against a comparator arm with 38.5 % days
abstinent and a %HDD of 36.9. Under a calibrated comparator the same trial
results imply different point differences (the model's placebo %HDD becomes
18.9), so every delta target has to be re-derived from each trial's own baseline
before the two can be combined. That is the work the next validation of this
model should do, and it should start from the two absolute COMBINE anchors
rather than from the deltas.

## 6. Map changes

- Added `B_RELIEF` (relief drinking spreads the within-day window as physical dependence rises) to the behaviour cluster, with edges to the window and pacing nodes.
- Added `WD_ACC` and `WD_RES` to the withdrawal cluster, with the build-up feeding the excitation index, the re-equilibration inhibiting it, and the build-up driving relief drinking — the loop that makes a dependent patient drink in the morning.
- The excitation-index node now states that the NMDA term is masked while ethanol is present.
- The disulfiram node now states that supervision is the active ingredient.
- Re-rendered: 254 nodes, 22 clusters, 410 edges.

## 7. References

132 entries, 21 sections. Every PMID was re-fetched from PubMed E-utilities on 2026-12-11 and its title compared with the citation; all 132 matched, authors and years included, and no entry was off-topic for this model. Nothing was added or removed — every source the v2 calibration table cites was already in the list.

## 8. Files

| File | State |
|---|---|
| `aud_mrgsolve_model.R` | v2.0 — 74 ODE states, 282 parameters, 21 scenarios, 58 calibration targets |
| `aud_calibration.csv` | new — the calibration table, one row per target |
| `aud_shiny_app.R` | 9 tabs, sources the model from the R file, phenotypes and regimens synced to v2 |
| `aud_qsp_model.dot` / `.svg` / `.png` | updated and re-rendered (150 dpi) |
| `aud_references.md` | 132/132 verified |
| `README.md` | updated for v2 |

## 9. Disclaimer

This model is for research and teaching. It is not a clinical decision tool, and nothing in it is advice about alcohol consumption, withdrawal management or medication. Alcohol withdrawal can be fatal and is managed by clinicians.
