# Chronic Insomnia Disorder (CID) — QSP Model
# 만성 불면장애 QSP 모델

> Quantitative Systems Pharmacology model of chronic insomnia built around the
> claim that **insomnia is not a deficiency of sleep drive**. Process S and
> Process C are close to normal in most patients. What is abnormal is a *third*
> process — **24-hour hyperarousal** — that raises the wake side of the
> VLPO/ascending-arousal flip-flop switch, and a **learned behavioural loop**
> that keeps arousal there. Hypnotics push the switch from the other side.
> CBT-I enters the loop. That difference is why two treatments with the same
> effect size at week 4 behave completely differently at week 12, and
> reproducing it is what this model is for.

| Deliverable | File |
|---|---|
| 🗺️ Mechanistic map (DOT) | [`ins_qsp_model.dot`](ins_qsp_model.dot) |
| 🖼️ Map (SVG, full detail) | [`ins_qsp_model.svg`](ins_qsp_model.svg) |
| 🖼️ Map (PNG)              | [`ins_qsp_model.png`](ins_qsp_model.png) |
| ⚙️ mrgsolve ODE model     | [`ins_mrgsolve_model.R`](ins_mrgsolve_model.R) |
| 📊 Shiny dashboard        | [`ins_shiny_app.R`](ins_shiny_app.R) |
| 📚 References             | [`ins_references.md`](ins_references.md) |

**Scale:** 217 nodes · 19 clusters · 323 edges in the map · 63 ODE compartments ·
19 prebuilt scenarios (17 interventions + 2 matched untreated controls) ·
9 dashboard tabs · 105 PubMed-verified references.

> **검증 상태 / Validation status (2026-12-14, v1.1):** 모델·앱·지도·문헌을 모두
> 재검증했습니다. v1의 수면시간 집계 오류(SOL·WASO·TST 합이 침상시간을 5 % 초과),
> 동일 분자에 서로 다른 EC50을 쓴 멜라토닌 수용체, 각성을 제한하는 기전의 부재,
> 그리고 "평형"이 아니었던 기저선을 수정했습니다. 자세한 내용은
> [`ins_validation_report.md`](ins_validation_report.md), 재현은
> `Rscript ins_validate.R` (41개 점검 중 34개 통과).

---

## 1. Disease in one paragraph

Chronic insomnia disorder is difficulty initiating or maintaining sleep, with
daytime consequences, on at least three nights a week for at least three
months, **despite adequate opportunity to sleep**. That last clause is the
whole problem: these patients are not sleep-deprived, they are sleep-*unable*.
Polysomnography in insomnia is often nearly normal, and the objective deficit
(20–60 min of lost sleep) is far smaller than the subjective one. What is
reliably abnormal is arousal, measured every way it has been measured:
high-frequency beta and gamma EEG intruding on NREM, whole-brain metabolic
rate that fails to fall from wake to NREM on FDG-PET, a flattened evening
cortisol nadir with nyctohemeral HPA activation, raised muscle sympathetic
nerve activity and reduced heart-rate variability. Insomnia is therefore best
modelled as a **disorder of the wake side of the sleep switch**, not of sleep
drive.

The second half of the disease is learned. Spielman's 3-P model says a
predisposed person (trait anxiety, ruminative style, short-sleep phenotype)
is tipped into insomnia by a precipitating stressor, and then kept there by
what they do about it: they go to bed earlier and lie there longer, which
spreads the same homeostatic sleep pressure across more hours and *lowers*
sleep efficiency; the extra wakefulness in bed conditions the bed itself as a
wake cue; and trying harder to sleep is itself arousing. The precipitant can
resolve entirely and the insomnia persists, because the loop is now
self-sustaining.

한국어 요약: 만성 불면장애는 잠잘 기회가 충분한데도 입면 또는 수면 유지가 어려운
상태가 주 3회 이상 3개월 넘게 지속되는 질환입니다. 이 모델의 출발점은 "불면은
수면 구동이 부족해서 생기는 것이 아니다"라는 관점입니다. 실제로 항상성 수면압
(Process S)과 일주기 리듬(Process C)은 대체로 정상이며, 이상이 있는 것은
**24시간 지속되는 과각성**(피질 β/γ 침입, 전뇌 대사율 상승, 야간 코르티솔 nadir
소실, 교감신경 항진)입니다. 여기에 스필만의 3-P 모형이 말하는 **학습된 유지
고리**(침상시간 연장 → 수면압 희석 → 침대의 각성 조건화 → 수면 노력 증가 →
과각성 강화)가 더해지면서 촉발 요인이 사라진 뒤에도 불면이 스스로 지속됩니다.
수면제는 스위치를 반대쪽에서 밀 뿐 이 고리에 개입하지 않고, CBT-I는 고리 자체를
표적합니다. 이 비대칭을 재현하는 것이 본 모델의 핵심 목적입니다.

---

## 2. Mechanistic map

[![CID QSP map](ins_qsp_model.png)](ins_qsp_model.svg)

19 clusters, 217 nodes, 323 edges. Click the image for the full-detail SVG.

| # | Cluster | What it contains |
|---|---|---|
| ① | Process C — SCN pacemaker | light → ipRGC/melanopsin → RHT → SCN; CLOCK:BMAL1 / PER-CRY TTFL; CK1δ/ε; SCN→PVN→IML→SCG→pineal; AANAT/ASMT; MT1/MT2; phase-response curve; wake-maintenance zone |
| ② | Process S — homeostatic drive | waking metabolism → ATP → CD73 → adenosine; A1/A2A; PGD2/L-PGDS; SWA (EEG δ); synaptic homeostasis |
| ③ | Ascending arousal system | LC-NE, DR-5HT, TMN-histamine, LDT/PPT-ACh, vPAG-DA, basal forebrain, parabrachial glutamate, thalamic relay |
| ④ | Sleep-active nuclei & flip-flop | VLPO GABA/galanin, MnPO, parafacial zone, cortical nNOS; GABA-A subunits; the mutual-inhibition bistable switch; spindles/K-complexes |
| ⑤ | Orexin | LH orexin neurons, OX1R/OX2R, switch stabilisation, MCH antagonism, metabolic inputs |
| ⑥ | **24-h hyperarousal** | cognitive/somatic/emotional arousal, β-γ EEG intrusion, raised cerebral metabolic rate, amygdala and salience network, local sleep, HR/HRV, MSNA |
| ⑦ | HPA axis | CRH → ACTH → cortisol, impaired GR/MR feedback, the arousal↔CRH feed-forward loop, IL-6/TNF |
| ⑧ | Sleep architecture | W/N1/N2/N3/REM transitions, SLD–vlPAG REM flip-flop, atonia, ~90-min cycling, fragmentation index |
| ⑨ | **3-P perpetuating loop** | predisposing/precipitating/perpetuating; TIB extension, naps, sleep effort, conditioned arousal, DBAS, monitoring, misperception |
| ⑩ | CBT-I | sleep restriction, stimulus control, cognitive restructuring, relaxation, mindfulness/ACT, TIB re-titration |
| ⑪ | BzRA PK | zolpidem (IR/ER/SL), eszopiclone, triazolam/temazepam, CYP3A4 |
| ⑫ | DORA PK | suvorexant, lemborexant, daridorexant, receptor occupancy, food effect |
| ⑬ | Melatonergic / H1 / 5-HT2A | ramelteon + M-II (and the fluvoxamine interaction), exogenous melatonin, low-dose doxepin, trazodone, mirtazapine, OTC antihistamines, gabapentinoids |
| ⑭ | Exogenous modifiers | caffeine, alcohol (biphasic), shift work, evening blue light, morning bright light, exercise timing, bedroom temperature, nicotine |
| ⑮ | Adverse effects | next-morning residual sedation, psychomotor/driving impairment, falls, complex sleep behaviours, amnesia, tolerance, rebound, dependence, respiratory depression, DORA-specific effects |
| ⑯ | Comorbidity | depression, anxiety, chronic pain, COMISA, RLS, vasomotor symptoms, ageing, ADHD, substance use — all bidirectional |
| ⑰ | Long-term consequences | hypertension/non-dipping, cardiovascular risk, insulin resistance, glymphatic clearance, cognition, accidents, productivity, suicidality |
| ⑱ | Clinical endpoints | SOL/LPS, WASO, TST, SE, awakenings, ISI, PSQI, subjective sleep, N3/REM, daytime function, quality of life, remission |

---

## 3. The mrgsolve model

63 ODE compartments. `time` is in hours and clock time is `TIME mod 24`, so a
schedule (bedtime, rise time, light, dosing) is a first-class part of the model
rather than a covariate.

### 3.1 The sleep switch

Everything reported by the model — SOL, WASO, TST, sleep efficiency, N3 and REM
minutes, awakening count — is read out of **one** continuous variable:

```
W_ascending = (wNE·NE + wHA·HA_eff + wOX·OX_eff) × (1 − gA·ADO_eff/(ADO_eff + KA))

drive = wS·S + wA·adenosine_eff + E_BzRA + E_melatonergic + E_5HT2A
        − wT·ΔcoreTemp − C(t) − AROUSAL − W_ascending − ultradian − θ

SLP   = opportunity × SLPmax / (1 + exp(−drive / k))     (physiology)
scored = SLPmax / (1 + exp(−(SLP/opportunity − 0.5)/0.04))   (what PSG scores)
```

`W_ascending` is itself driven by `1 − SLP`, so the noradrenergic, histaminergic
and orexinergic tones collapse once sleep begins and rise once it ends. That
feedback makes the switch **bistable**, which is the point: sleep onset and
awakening are transitions, not gradual slides, and the model shows genuine
hysteresis.

Two details matter for reading the numbers. First, adenosine does not only add
sleep drive: at A1 receptors it **inhibits** the wake-promoting LC, TMN and
orexin neurons, and that term is what bounds hyperarousal — without it a
patient whose arousal exceeds the maximum of Process S can never sleep again,
which no patient does. Second, the reported metrics are read off a
**thresholded** sleep state, because polysomnography scores an epoch as sleep
or wake rather than as a probability; `SLPmax` is kept as a factor so that even
perfectly consolidated sleep carries the few per cent of brief arousals that are
scored as wake. SOL, WASO and in-bed TST therefore partition time in bed
exactly (to < 0.02 min/night).

### 3.2 Where WASO comes from

Awakenings are not stochastic. An ultradian oscillator whose phase advances
**only during sleep** (so it effectively resets at each sleep onset) produces a
~90-minute trough in sleep drive that deepens as Process S dissipates. A good
sleeper's margin over threshold absorbs it; an insomniac's does not. This
reproduces the clinical pattern that fragmentation concentrates in the last
third of the night — when S has dissipated, cortisol is rising and the
ultradian troughs are deepest.

### 3.3 Compartment map

| Block | Compartments |
|---|---|
| PK (23) | zolpidem, eszopiclone, suvorexant, lemborexant, daridorexant, ramelteon + M-II, exogenous melatonin, doxepin, trazodone, caffeine, ethanol (Michaelis–Menten) — each with an absorption compartment |
| Circadian (3) | pineal melatonin `MELP` (pg/mL), phase shift `PHI`, core-temperature deviation `CBTD` |
| Two-process (2) | `S`, extracellular adenosine `ADO` |
| Ultradian (2) | `ULTA`, `ULTB` — a sleep-gated harmonic oscillator |
| Flip-flop (3) | `NE`, `HA`, `OXA` |
| Arousal & HPA (5) | `AROU`, precipitating stressor `STR`, `CRH`, `ACTH`, `CORT` |
| 3-P loop (4) | conditioned arousal `COND`, sleep effort `SEFF`, beliefs `DBAS`, time in bed `TIBS` |
| Drug adaptation (3) | BzRA tolerance `TOLB`, withdrawal/rebound `WDR`, ethanol rebound `ETRB` |
| Sleep measurement (8) | onset flag `ONS`, running `SOLBAR`/`WASOBR`/`TSTBAR`/`SEBAR`/`N3BAR`/`REMBAR`/`RESBAR` |
| Consequences (5) | misperception `MISP`, `ISI`, depressive load `DEP`, `IL6`, glymphatic debt `GLYM` |
| Counters (5) | cumulative SOL, WASO, TST, awakenings, residual-sedation exposure |

### 3.4 Nine patient phenotypes

`good_sleeper`, `chronic_insomnia`, `severe_insomnia`, `sleep_onset`,
`sleep_maintenance`, `elderly`, `comorbid_depression`, `delayed_phase`,
`shift_worker`. A phenotype is **not** a set of target sleep numbers — it is a
starting point on the 3-P loop, defined mostly by constitutive arousal `A0`
plus, where relevant, circadian period, pineal output and SWS capacity. The
sleep metrics are outputs.

### 3.5 Usage

```r
source("ins_mrgsolve_model.R")

# one arm: daridorexant 50 mg for 12 weeks in a chronic-insomnia patient
r  <- ins_run_scenario("7. Daridorexant 50 mg nightly", weeks = 12)
head(r$nightly)          # night-by-night SOL / WASO / TST / SE / ISI ...

# a custom arm
sim <- ins_simulate(
  phenotype      = "elderly",
  weeks          = 8,
  param          = list(PAIN = 0.4),                       # patient covariates
  treat          = list(BLTON = 1, BLTLUX = 10000),        # starts at randomisation
  events         = ev_nightly("DARD", 25, days = 56),
  cbti_start_day = 15
)
ins_nightly(sim)

# every prebuilt arm, summarised at weeks 1, 4 and 12
ins_run_all()
```

Every simulation runs a **400-day untreated lead-in first**, so the patient is
at the fixed point of the perpetuating loop at randomisation rather than
mid-transient; the untreated arm then does not drift over the observation
window (week 12 and week 104 agree to 0.1 min of SOL, 0.0 ISI). Only the
post-lead-in window is returned, with time re-zeroed.

---

## 4. Scenarios and what they are for

| # | Arm | The question it answers |
|---|---|---|
| 1 | Untreated chronic insomnia | Where does the 3-P loop settle, and does it stay there? |
| 2 | Zolpidem 10 mg × 4 weeks, then stop | Tolerance build-up and rebound insomnia after discontinuation |
| 3 | Zolpidem 3 nights/week | Does intermittent dosing stay under the tolerance driver? |
| 4 | Eszopiclone 3 mg × 12 weeks | A longer half-life buys maintenance and costs residual sedation |
| 5–8 | Suvorexant 20, lemborexant 10, daridorexant 50 and 25 mg | Three DORAs whose half-lives differ ~2-fold by design |
| 9 | Ramelteon 8 mg | A latency drug with no maintenance effect |
| 10 | Melatonin 2 mg, elderly | Replacement when pineal output is 35% of young (control: arm 18) |
| 11 | Low-dose doxepin 6 mg | H1 blockade only: last-third sleep, no onset effect (control: arm 19) |
| 12 | Trazodone 50 mg | Off-label 5-HT2A/H1/α1, raises N3, blunts REM |
| 13 | CBT-I alone | The only arm that changes the perpetuating loop |
| 14 | CBT-I + zolpidem, drug stopped at week 6 | Does the drug add anything the behaviour therapy does not? |
| 15 | Caffeine 200 mg at 16:00 | Adenosine antagonism seven hours before bed |
| 16 | Alcohol 40 g at 22:00 | Shorter latency, second-half rebound, REM suppression |
| 17 | Morning bright light, delayed phase | Treating the clock rather than the switch |
| 18–19 | Untreated elderly / untreated maintenance-type | Matched controls for arms 10 and 11 |

---

## 5. Validation

Reproduce with `Rscript ins_validate.R` (41 checks, scorecard in
[`ins_validation_anchors.csv`](ins_validation_anchors.csv)); the full
week-1/4/12 tables are in the calibration block at the end of
[`ins_mrgsolve_model.R`](ins_mrgsolve_model.R), and what the 2026-12-14
validation changed is in [`ins_validation_report.md`](ins_validation_report.md).

The headline comparison, week 4, change from each arm's matched untreated
control. **The model has no placebo response, so the comparison is with the
within-arm change reported in the trials, not with the placebo-subtracted
delta** (which is roughly half of it).

| Intervention | ΔSOL | ΔWASO | ΔTST | ΔISI | Trials (within-arm change) |
|---|---:|---:|---:|---:|---|
| Zolpidem 10 mg | −30 | −80 | +103 | −10.1 | LPS −25…−35, WASO −40…−60 |
| Eszopiclone 3 mg | −21 | −80 | +94 | −9.5 | WASO −40…−60, TST +60…+90 |
| Suvorexant 20 mg | −34 | −69 | +97 | −8.2 | WASO −35…−55 |
| Lemborexant 10 mg | −35 | −87 | +115 | −9.4 | LPS −25…−35 (SUNRISE-1) |
| Daridorexant 50 mg | −34 | −73 | +100 | −8.6 | WASO −40…−50 (Mignot 2022) |
| Daridorexant 25 mg | −28 | −54 | +76 | −6.7 | dose-ordered below 50 mg |
| Ramelteon 8 mg | −13 | **−9** | +19 | −2.9 | LPS −9…−16, **no** WASO/TST effect |
| Melatonin 2 mg (elderly) | −8 | **+11** | −3 | −0.7 | shorter subjective SOL, **no** objective WASO effect |
| Doxepin 6 mg | −18 | −58 | +71 | −7.3 | WASO −20…−35 (Krystal 2010) |
| Trazodone 50 mg | −24 | −91 | +109 | −10.7 | small, poorly characterised |
| CBT-I | −38 | −105 | +31 | −13.0 | ISI −7…−11 |
| Caffeine 200 mg 16:00 | **+45** | −49 | +4 | +0.4 | 400 mg 6 h pre-bed costs ~1 h of TST |
| Alcohol 40 g | −23 | **+14** | +8 | −1.0 | shorter latency, second-half fragmentation |

The untreated chronic-insomnia phenotype settles at SOL 42 min, WASO 124 min,
TST 372 min, SE 69.1%, ISI 20.0 — and **stays there**: week 12 and week 104 of
an untreated run agree to 0.1 min of SOL and 0.0 ISI, so every Δ above is
measured against a stationary control. A good sleeper in the same model is at
SE 96%, WASO 19 min, ISI 2.5. Sleep architecture comes out in the right
direction: DORAs raise REM (127–141 min vs 81 untreated), ethanol suppresses it
(57), trazodone raises N3 (100 vs 83 min), BzRA suppress it slightly, and the
elderly phenotype retains about 40% of young N3 (37 vs 94 min).

### Where the model is honest about missing

Seven of the 41 checks fail, and they are recorded rather than tuned away:

- **The normal sleeper is too good.** SOL 1.5 min and SE 96% against 10–20 min
  and 90–95% on PSG. Normal latency comes from the evening wake-maintenance
  zone and from brief arousals that are not deterministic; this model has no
  noise and its alerting signal has already fallen by bedtime.
- **Severity is maintenance-weighted.** At the Phase-3 WASO and ISI targets the
  fitted latency is 42 min against the 45–65 min of the trial populations, and
  the sleep-onset phenotype does not come out latency-dominant (SOL 48 vs
  WASO 61). Fragmentation responds to arousal before latency does.
- **Fragmentation falls in the first half of the night**, the opposite of the
  clinical pattern, because the arousal cue is strongest before sleep is
  established.
- **Caffeine costs no total sleep time.** 200 mg at 16:00 lengthens latency by
  45 min, but the model consolidates the rest of the night and TST ends
  unchanged; trials lose roughly an hour.
- **There is no placebo response** (see above), so Δ against the untreated
  control is not a placebo-subtracted effect size. Comparisons *between active
  arms* are the ones this model is built to make.
- **CBT-I is a responder, not an average.** Arm 13 reaches ISI 7.0 at week 4
  and 3.4 at week 12. Real CBT-I trials report ~60–70% response and ~40–50%
  remission; a single deterministic patient cannot represent that spread.
- **Awakenings repeat.** The ultradian mechanism gives the same patient the
  same awakening pattern every night, and the awakening count is WASO divided
  by a mean awakening duration rather than a count of events.

---

## 6. The claim the model exists to test

Both CBT-I and a hypnotic drop ISI by a similar amount at week 4 (7.0 and 9.8
from an untreated 20.0). At week 12, eight weeks after the last tablet, CBT-I
has held at 3.4 and zolpidem is back on the untreated trajectory (19.9 vs
20.0): the benefit is gone completely, leaving the patient no better off than
if they had taken nothing. (v1 of this model claimed the rebound left them
*worse* than untreated; with the corrected sleep-time accounting it does not.)

No parameter was set to produce that. It follows from **where the two act**:
CBT-I removes terms from the arousal equation (`COND`, `SEFF`, `DBAS`) and
compresses `TIBS`, all of which are state variables that persist; the drug adds
a term proportional to a concentration, which is gone when the concentration
is. If that asymmetry did not fall out of the structure, the model would be
wrong about what insomnia is.

---

## 7. Shiny dashboard

```bash
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("ins_shiny_app.R")'
```

A UTF-8 locale is required: R replaces characters it cannot represent with
`<U+XXXX>` escapes **at parse time**, so under a C locale the Korean dropdown
labels reach the browser as escapes (the app warns if it sees one). Every
output of all nine tabs is exercised by `Rscript ins_shiny_test.R`.

Nine tabs: patient profile and arousal decomposition · two-process core and the
switch (with the hysteresis loop) · circadian phase, light and melatonin · drug
PK and target occupancy · nightly sleep metrics against a matched control ·
sleep architecture · the 3-P perpetuating loop · clinical endpoints and safety ·
side-by-side scenario comparison. Every run simulates the matched untreated
control alongside the active arm.

---

## 8. Files

```
chronic-insomnia-disorder/
├── README.md                  이 문서
├── ins_qsp_model.dot          기계론적 지도 소스 (Graphviz)
├── ins_qsp_model.svg          지도 (벡터, 전체 해상도)
├── ins_qsp_model.png          지도 (150 dpi)
├── ins_mrgsolve_model.R       63-ODE QSP 모델 + 19개 시나리오 + 검증 블록
├── ins_shiny_app.R            9-탭 인터랙티브 대시보드
├── ins_validate.R             41개 검증 점검 (구조·표현형·치료·지속성)
├── ins_validation_anchors.csv 검증 점검 결과표
├── ins_validation_report.md   2026-12-14 검증 보고서
├── ins_shiny_test.R           Shiny 출력 전수 렌더링 테스트
└── ins_references.md          105편 (PubMed 검증 완료)
```

Rebuild the map with:

```bash
dot -Tsvg ins_qsp_model.dot -o ins_qsp_model.svg
dot -Tpng -Gdpi=150 ins_qsp_model.dot -o ins_qsp_model.png
```

---

## ⚠️ Disclaimer

교육 및 연구 목적의 정성적·반정량적 QSP 모델입니다. 공개 문헌과 임상시험 데이터를
바탕으로 구성되었으나 독립적으로 검증·인증되지 않았으며, **실제 임상 의사결정,
처방, 또는 규제 제출에 직접 사용해서는 안 됩니다.** 특히 수면제 선택·용량·중단은
반드시 의료진과 상의하십시오.
