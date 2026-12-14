# Chronic insomnia disorder QSP model — validation report

**Date (UTC):** 2026-12-14 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-insomnia-disorder/` · **Verdict:** PARTIAL → PASS (v1.1, 7 misses recorded)

Reproduce with (R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0):

```bash
Rscript ins_validate.R                       # 41 structural / phenotype / treatment checks
Rscript ins_shiny_test.R                     # every Shiny output under testServer
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("ins_shiny_app.R")'
python3 ../scripts/validate_refs.py ins_references.md
dot -Tsvg ins_qsp_model.dot -o ins_qsp_model.svg
```

---

## 1. What v1 got right

Unlike most models in this library at first validation, v1 **built, ran and
reproduced its own published numbers**. `mcode()` compiled the 63-compartment
model without patching, all 19 scenarios ran, and the week-1/4/12 table printed
in the file matched a fresh `ins_run_all()` to the last digit. All **105 PMIDs
verified** against PubMed E-utilities (105/105, no corrections needed). The
PK is sound: every apparent half-life is inside its published range — zolpidem
2.5 h, eszopiclone 6.0 h, suvorexant 12.0 h, lemborexant 17.0 h, daridorexant
7.9 h, ramelteon 1.5 h with M-II 3.0 h, doxepin 15.0 h, trazodone 7.0 h,
caffeine 5.0 h, ethanol Michaelis–Menten at ~0.15 g/L/h.

So this validation is about the science, not about getting the code to start.

## 2. What was wrong

### 2.1 The sleep-time accounting double-counted, and most reported WASO was not wake

v1 integrated the three sleep metrics independently:

```
rSOL  = 60·inBed·(1 − ONS)        rWASO = 60·inBed·ONS·(1 − SLP)      rTST = 60·SLP
```

`SLP` is a continuous sleep *probability*, and the onset indicator `ONS` lags
sleep by about ten minutes, so a patient accrued **latency and sleep at the same
time**, and "wake after sleep onset" was the fractional part of a probability
rather than a scored awakening. Measured over one night:

| | TIB | SOL | WASO | TST | SOL+WASO+TST |
|---|---|---|---|---|---|
| good sleeper | 510 | 19.9 | 24.2 | 491.6 | **535.6** (+5 %) |
| chronic insomnia | 535 | 42.6 | 107.9 | 395.6 | **546.1** |

The good sleeper's sleep probability never fell below 0.48 all night: there were
no awakenings at all, only a smear. v1.1 reads the metrics off a **thresholded**
state, as PSG scores epochs, and SOL, WASO and in-bed TST now partition time in
bed to within 0.02 min on every night of every arm.

### 2.2 With honest scoring, v1's parameterisation had no insomnia — only two attractors

Once the smear was removed, the model collapsed into a near-step function of the
constitutive arousal `A0`: below the threshold everything slept at SE 96–100 %,
above it everything fell to SE ~50 % with ISI pinned at its cap of 28, with a
window of about 0.02 in `A0` in between. The reason is structural: nothing in v1
bounded arousal, so once arousal exceeded the maximum of Process S the patient
could **never sleep again**, which no patient does.

v1.1 adds the missing mechanism — adenosine acting at A1 receptors inhibits the
wake-promoting LC, TMN and orexin neurons:

```
W_ascending ← W_ascending × (1 − GADOW·ADO_eff/(ADO_eff + KADOW))
```

Severity then becomes graded in `A0`, and a sleep-deprived patient eventually
sleeps. The map now carries those three inhibition edges.

### 2.3 One molecule, two EC50s — and ramelteon behaved like a maintenance hypnotic

v1 gave endogenous melatonin `EC50MLE = 45 pg/mL` and exogenous melatonin
`EC50MLX = 280 pg/mL`: the same molecule, at the same receptor, in the same
units. They now share one `EC50MEL` and are summed before the Hill term, which
is also what the map always showed.

The consequence was pharmacological. In v1 ramelteon 8 mg reduced WASO by
**53 min** and raised TST by 71 min — as much as a Z-drug — against trials that
find a latency effect and **no** WASO or TST effect, a mismatch printed in v1's
own literature column and never acted on. With one saturating receptor pool,
nocturnal pineal output already occupies most of it, so an MT agonist adds drive
mainly around sleep onset, before DLMO. Ramelteon is now ΔSOL −13, ΔWASO −9.

### 2.4 The "chronic equilibrium" baseline was a transient

v1 ran a 150-day lead-in and called the end state the long-run equilibrium. It
was not. Run on untreated, v1's patient kept deteriorating:

| | day 150 (week 1) | week 12 | week 52 | week 104 |
|---|---|---|---|---|
| SOL | 46.6 | 50.7 | 62.6 | 62.6 |
| WASO | 100.4 | 109.6 | 114.5 | 114.5 |
| ISI | 18.3 | 19.7 | 22.2 | 22.2 |

and the published baseline depended on how long the lead-in was (ISI 15.2 after
50 days, 18.9 after 150, 22.2 after 400). Every "change from control" was
therefore measured against a control that was itself getting worse. v1.1 runs a
**400-day lead-in**: week 12 and week 104 of the untreated arm now agree to
0.1 min of SOL and 0.0 ISI.

### 2.5 Smaller items

* The file header declared 61 ODE compartments; there are 63 (the README was right).
* `README` claimed 329 map edges; the file has 323 after this update (318 before).
* The Shiny app's phenotype and drug dropdowns reached the browser as
  `<U+B9CC><U+C131>…`. R substitutes `<U+XXXX>` escapes **at parse time** when the
  locale cannot represent a character, so nothing inside the app can undo it; the
  app now warns and the README documents `LC_ALL=C.UTF-8`.
* `ins_shiny_test.R` and `ins_validate.R` did not exist; both are added.

## 3. What v1.1 refits

Structure fixed first, then one parameter per anchor:

| Parameter | v1 → v1.1 | Anchor |
|---|---|---|
| sleep-time accounting | smeared → partition + epoch scoring | SOL+WASO+TST = TIB |
| `GADOW` 0.55, `KADOW` 1.45 | new | severity must be graded, not bimodal |
| `EC50MEL` 25 pg/mL | replaces 45/280 | ramelteon: latency effect, no WASO effect |
| `EMAXMT` 0.62 → 0.30 | | ramelteon LPS −9…−16 min |
| `AULT` 0.30 → 0.50 | | normal WASO 20–40 min, 2–5 awakenings |
| `GCOND`/`GSEFF`/`GDBAS` ×0.85 | | Phase-3 entry WASO and SE |
| `FONSX` 0.55 | new | the arousal cue is pre-sleep, so it lengthens latency |
| `TPKC` 18.5 → 18.9 | | insomnia latency (wake-maintenance zone) |
| `A0` per phenotype | all nine refitted | each phenotype's own PSG/ISI target |
| lead-in 150 → 400 d | | the baseline must be a fixed point |

## 4. Scorecard — 34 / 41

Full table in `ins_validation_anchors.csv`. Phenotypes at week 12:

| phenotype | SOL | WASO | TST | SE | ISI | N3 | REM | awakenings |
|---|---|---|---|---|---|---|---|---|
| good sleeper | 1.5 | 18.9 | 490 | 96.0 | 2.5 | 94 | 122 | 2.6 |
| chronic insomnia | 42.1 | 124.3 | 372 | 69.1 | 20.0 | 83 | 81 | 12.0 |
| severe insomnia | 76.9 | 108.7 | 379 | 67.1 | 24.9 | 85 | 84 | 11.2 |
| sleep-onset type | 48.1 | 61.1 | 424 | 79.5 | 15.4 | 89 | 97 | 7.1 |
| sleep-maintenance type | 25.2 | 119.8 | 404 | 73.6 | 17.4 | 61 | 87 | 12.1 |
| elderly | 12.8 | 154.9 | 390 | 69.9 | 17.5 | 37 | 87 | 14.6 |
| comorbid depression | 45.3 | 109.4 | 403 | 72.3 | 20.0 | 86 | 106 | 10.9 |
| delayed phase | 99.0 | 42.9 | 377 | 72.6 | 19.1 | 86 | 80 | 5.5 |
| shift worker | 55.8 | 57.0 | 358 | 73.7 | 15.7 | 85 | 79 | 5.8 |

Treatment anchors (week 4, change from the matched untreated control, compared
with **within-arm** trial changes because the model has no placebo response) are
in the README and in the calibration block of the model file. Hits include every
hypnotic class ordering, daridorexant 50 > 25 mg, ramelteon as a latency-only
drug, melatonin in the elderly shortening latency with no objective WASO effect,
doxepin as a WASO drug, DORAs raising REM, zolpidem suppressing N3, ethanol
suppressing REM, alcohol's second-half rebound, and the three persistence checks
that the model exists to make.

### The seven misses

| # | Check | Observed | Model |
|---|---|---|---|
| 1 | good sleeper SE | 90–95 % | 96.0 % |
| 2 | good sleeper SOL | 10–20 min | 1.5 min |
| 3 | chronic insomnia LPS at entry | 45–65 min | 42 min |
| 4 | sleep-onset phenotype is latency-dominant | SOL > WASO | 48 vs 61 |
| 5 | caffeine 200 mg at 16:00 costs TST | ΔTST < 0 | +4 min |
| 6 | trazodone raises the N3 **fraction** | higher | 21 % vs 22 % (absolute N3 100 vs 83 min) |
| 7 | baseline independent of lead-in length | < 1.5 ISI over 100–300 d | 2.07 (150 d and 300 d agree; 100 d does not) |

Misses 1–4 are one defect seen from four sides: this model expresses severity as
fragmentation before it expresses it as latency, and it has no noise, so a normal
sleeper crosses the switch essentially instantly. Fixing it properly needs a
stochastic or finer-grained onset process, not another parameter. Miss 5 is the
same thing: caffeine delays onset and the model then consolidates the rest of the
night. Miss 6 is a denominator artefact (trazodone raises both N3 and TST).
A related, unscored observation: with the arousal cue strongest before sleep is
established, awakenings now fall in the first half of the night, the opposite of
the clinical last-third pattern.

## 5. The headline claim survives

The model exists to show that CBT-I and a hypnotic with the same acute effect
behave differently months later. After the rebuild, with nothing tuned to produce
it: ISI at week 4 is 7.0 (CBT-I) vs 9.8 (zolpidem) from an untreated 20.0; at
week 12, eight weeks after the last tablet, CBT-I holds at 3.4 and zolpidem is
back at 19.9 against an untreated 20.0. One correction to v1's claim: v1 said the
rebound left the patient *worse* than untreated (ISI 22.0 vs 19.7); that was an
artefact of the drifting control and the smeared accounting. It leaves them
exactly where they started.

## 6. References, map and app

* **References 105/105 verified** against PubMed E-utilities; no PMID was wrong,
  missing or fabricated — the only reference file in this library so far to pass
  unchanged on first validation.
* **Map** re-rendered (217 nodes, 19 clusters, 323 edges) with the adenosine→LC/
  TMN/orexin inhibition, the pre-sleep arousal cue and the onset-selective
  melatonergic edge added so that the map matches the ODEs.
* **Shiny**: all 98 outputs render under `testServer` across four input states
  plus the scenario tab, and the app was launched and all nine tabs viewed in
  headless Chromium with no Shiny errors.
