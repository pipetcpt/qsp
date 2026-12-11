# Anorexia Nervosa (AN) — QSP Model

> Integrated Quantitative Systems Pharmacology model of anorexia nervosa,
> linking eating-disorder cognition and compulsive restriction to a
> Forbes-partitioned **energy-balance / body-composition** core, the
> **starvation neuroendocrine cascade** (leptin · ghrelin · low-T3 ·
> hypercortisolemia · GnRH/estradiol · GH resistance with low IGF-1),
> **uncoupled bone remodeling** (P1NP down / CTX up → BMD Z-score),
> **cardiac adaptation** (bradycardia, QTc) and the hazard that nutritional
> rehabilitation itself creates — the **refeeding syndrome** — with PK/PD for
> olanzapine, fluoxetine (nutritionally gated), transdermal estradiol,
> teriparatide, risedronate and psychotherapy.

| Deliverable | File |
|---|---|
| 🗺️ Mechanistic map (DOT) | [`an_qsp_model.dot`](an_qsp_model.dot) |
| 🖼️ Map (SVG)             | [`an_qsp_model.svg`](an_qsp_model.svg) |
| 🖼️ Map (PNG, 150 dpi)    | [`an_qsp_model.png`](an_qsp_model.png) |
| ⚙️ mrgsolve ODE model     | [`an_mrgsolve_model.R`](an_mrgsolve_model.R) |
| 📊 Shiny dashboard        | [`an_shiny_app.R`](an_shiny_app.R) |
| 🧪 Simulation helpers     | [`an_sim.R`](an_sim.R) |
| ✅ Validation suite       | [`an_validation.R`](an_validation.R) → [`an_calibration.csv`](an_calibration.csv), [`an_validation_output.txt`](an_validation_output.txt) |
| 📋 Validation report      | [`an_validation_report.md`](an_validation_report.md) |
| 📚 References (80)        | [`an_references.md`](an_references.md) |

---

## 1. Disease in one paragraph

Anorexia nervosa is the psychiatric illness with the highest mortality
(standardized mortality ratio ≈ 5.9). Cognitively driven restriction — fear of
weight gain, body-image distortion, habit-entrenched food avoidance and
compulsive exercise — holds intake below requirement, and the resulting
**negative energy balance** triggers a coordinated, largely *adaptive*
starvation response: fat and lean mass fall, resting energy expenditure is
suppressed *beyond* what body composition predicts (adaptive thermogenesis),
leptin collapses, free T3 falls with a normal TSH, cortisol rises, hepatic GH
resistance drops IGF-1, and the GnRH pulse generator switches off, producing
functional hypothalamic amenorrhea. Two of these arms converge on the skeleton:
low IGF-1 and low leptin suppress **bone formation** while estrogen deficiency
and hypercortisolemia accelerate **resorption**, giving AN its characteristic
*low-formation/high-resorption* uncoupling — unlike post-menopausal
high-turnover loss — with BMD Z-score decline, failure to accrue peak bone mass
and fragility fracture. Low T3 and vagal predominance produce bradycardia, and
electrolyte loss (purging) lengthens QTc. Critically, **starvation itself
perpetuates the cognition** (the Minnesota Semi-Starvation Experiment
reproduced AN-like rigidity and food preoccupation in healthy volunteers), so
nutritional restoration is a prerequisite for psychological recovery rather
than a consequence of it. But refeeding carries its own hazard: an insulin
surge drives phosphate, potassium and magnesium intracellularly onto an occult
total-body deficit and consumes thiamine — the **refeeding syndrome**.

## 2. Mechanistic map — 22 clusters, 206 nodes, 295 edges (81 inhibitory, drawn as tee arrows)

1. Predisposition & risk architecture (polygenic liability, metabo-psychiatric GWAS loci, female sex, pubertal estrogen surge, perfectionism, harm avoidance, thin-ideal exposure, dieting trigger, microbiome, stressors)
2. Cognitive-affective neurocircuitry (ventral/dorsal striatum, restriction-as-habit, reward prediction error, food-cue anticipatory anxiety, insula interoception, body-image distortion, amygdala, dlPFC, OFC, set-shifting, **ED cognition drive**, **starvation perpetuation**)
3. Neurotransmitter & neurotrophic systems (5-HT1A/5-HT2A, tryptophan availability, dopamine D2/D3, noradrenergic tone, GABA/glutamate, endogenous opioids, BDNF)
4. Hypothalamic energy-balance circuitry (ARC NPY/AgRP vs POMC/CART, α-MSH, MC4R, PVN, LHA orexin, AMPK/mTOR, LepRb-STAT3, GHSR-1a, kisspeptin, starvation-induced hyperactivity)
5. Gut-brain peptides & GI physiology (acyl-ghrelin, PYY 3-36, GLP-1, CCK, insulin, gastroparesis, early satiety, constipation, SMA syndrome, microbiome/SCFA)
6. Energy balance & body composition (intake, meal plan, restriction, purging, exercise, REE, adaptive thermogenesis, TEF, TEE, FM, FFM, BMI, %mBMI)
7. Adipose endocrine axis (adipocyte mass, leptin, adiponectin, FFA, ketones, brown fat, hypothermia, lanugo)
8. HPA axis (CRH, ACTH, cortisol, urinary free cortisol, GR feedback resistance, catabolic drive)
9. HPG axis & functional hypothalamic amenorrhea (GnRH pulsatility, LH/FSH, follicular arrest, estradiol, progesterone, amenorrhea, male testosterone, subfertility)
10. GH/IGF-1 resistance axis (GH secretion, hepatic GHR-STAT5, IGF-1, IGFBP-1/3, growth arrest, FGF21)
11. Thyroid — low-T3 (euthyroid sick) syndrome (TRH/TSH, T4, deiodinase D1/D3 shift, free T3, reverse T3)
12. Bone remodeling & skeletal outcomes (osteoblast/osteoclast, RANKL/OPG, sclerostin, MSC-to-adipocyte switch, marrow adiposity, P1NP, CTX, BMD Z-score, microarchitecture, peak bone mass, fracture)
13. Cardiovascular & autonomic adaptation (vagal predominance, sympathetic withdrawal, bradycardia, orthostasis, LV mass loss, MVP, pericardial effusion, QTc, arrhythmia, refeeding cardiac failure)
14. Hematologic · hepatic · immune · renal (gelatinous marrow, cytopenias, starvation hepatitis, refeeding steatosis, hypoglycemia, immune dysfunction, pseudo-Bartter)
15. Electrolytes, refeeding syndrome & micronutrients (occult phosphate depletion, carbohydrate load, insulin surge, intracellular shift, phosphate/potassium/magnesium, ATP & 2,3-DPG, thiamine, Wernicke risk, edema, repletion)
16. Purging-subtype complications (vomiting, laxative abuse, metabolic alkalosis, hypokalemia, dental erosion, esophageal injury, Russell's sign)
17. Drug PK/PD — olanzapine (absorption, CYP1A2/UGT1A4, H1/5-HT2C appetite, D2 occupancy, metabolic AEs)
18. Drug PK/PD — fluoxetine (norfluoxetine, SERT occupancy, **nutritional efficacy gate**, relapse prevention)
19. Drug PK/PD — bone-targeted therapy (transdermal E2 vs oral contraceptive first pass, teriparatide, risedronate, vitamin D/calcium)
20. Psychological & nutritional interventions (FBT, CBT-E, MANTRA/SSCM, engagement, admission, higher-calorie vs conservative refeeding, post-discharge relapse)
21. Clinical endpoints (BMI/%mBMI, EDE-Q, menses resumption, BMD Z-score, HR/medical stability, phosphate nadir, weight restoration, length of stay, relapse, SMR, quality of life)
22. v2 ODE model core (defended-weight set point, consolidated cognitive change, meal-supervision share, starvation index, tissue-adapted intake, adolescent bone accrual)

```bash
dot -Tsvg an_qsp_model.dot -o an_qsp_model.svg
dot -Tpng -Gdpi=150 an_qsp_model.dot -o an_qsp_model.png
```

## 3. mrgsolve model (v2) — 32 ODE compartments, days

v2 was rebuilt during the 2026-12-11 validation ([`an_validation_report.md`](an_validation_report.md)).

| Block | Compartments |
|---|---|
| Drug PK (8) | `OLZ_GUT`, `OLZ_C` (olanzapine, mg → ng/mL), `FLX_C`, `NFLX_C` (fluoxetine/norfluoxetine), `E2_DEP`, `E2_X` (transdermal estradiol), `TPTD` (teriparatide effect compartment), `BIS` (risedronate on bone) |
| Psychotherapy (2) | `THERAPY` (session engagement), `COG` (consolidated cognitive change) |
| Behaviour & energetics (6) | `DRIVE`, `EI`, `EI_ADAPT`, `FM`, `FFM`, `ADAPT` |
| Neuroendocrine (7) | `LEP`, `GHRL`, `T3`, `CORT`, `GNRH`, `E2`, `IGF1` |
| Bone (3) | `P1NP`, `CTX` (ratios to age norm), `BMDR` (BMD relative to presentation → Z-score against accruing peers) |
| Cardiac (1) | `HR` (QTc derived) |
| Refeeding (5) | `DEPL`, `PHOS`, `POT`, `MG`, `THIA` |

Structural choices:

* **Exact untreated steady state.** The presenting BMI is the weight the
  patient defends at the untreated drive, so with no treatment every state
  except cumulative BMD stays put (10-year relative drift ≈ 1e-7). v1 had no steady
  state: untreated BMI fell 14 → 11.3 and the BMD Z-score fell 1.1 per year
  without bound.
* **Defended-weight set point.** Self-chosen intake corrects toward a target
  %mBMI that rises as drive falls; starvation raises drive (Minnesota effect),
  so low weight perpetuates the illness.
* **Who controls the meals.** A meal plan works through the share of its
  excess that is actually eaten: supervised inpatient 0.95, parents in FBT
  0.35, individual therapy 0.30 × (1 − drive). This is the mechanism behind
  FBT > individual therapy (Lock 2010).
* **Durable vs direct therapy effects.** Sessions lower drive directly while
  they last (25 % max) and build consolidated change (`COG`, 60 % max) that
  persists after treatment ends, so remission can keep rising during
  follow-up.
* **Bone.** Formation follows IGF-1, cortisol and marrow fat. Resorption
  follows growth turnover (low in adolescents, Misra 2011), oestrogen
  deficit and cortisol. Adolescents also have to keep up with peer
  peak-bone accrual (3 %/y), which depends on oestrogen.
* **Refeeding.** The phosphate shift = insulin surge (intake above the
  tissue-adapted intake, saturating) × occult deficit², so the nadir depends
  much more on %mBMI than on calories (Golden 2013, O'Connor 2016).

### 16 prebuilt scenarios (`AN_SCENARIOS` in `an_sim.R`; simulator output)

| Scenario | BMI start | kg/week, weeks 1-4 | BMI end | PO₄ nadir (mg/dL) | EDE-Q end | ΔBMD Z | Days |
|---|---|---|---|---|---|---|---|
| Untreated (weight-stable chronic AN) | 14.0 | +0.00 | 14.0 | 3.90 | 4.49 | −0.70 | 730 |
| Inpatient higher-calorie refeeding (2000 + 200/d), FBT after day 42 | 14.0 | +1.52 | 19.0 | 2.94 | 1.53 | −0.26 | 365 |
| Inpatient lower-calorie refeeding (1400 + 100/d), FBT after day 42 | 14.0 | +1.02 | 18.9 | 3.12 | 1.55 | −0.27 | 365 |
| Steep escalation, severe chronic AN, no prophylaxis | 12.3 | +1.97 | 18.5 | 1.64 | 3.05 | −0.06 | 60 |
| Steep escalation + phosphate/Mg/thiamine prophylaxis | 12.3 | +1.97 | 18.5 | 3.52 | 3.05 | −0.06 | 60 |
| Outpatient FBT, adolescent (Lock 2010 schedule) | 17.4 | +0.13 | 19.8 | 3.72 | 1.48 | −0.21 | 730 |
| Outpatient individual therapy (AFT), adolescent | 17.4 | +0.07 | 19.5 | 3.78 | 1.58 | −0.23 | 730 |
| Adult CBT-E, 40 sessions over 40 weeks | 16.7 | +0.06 | 18.9 | 3.75 | 2.53 | −0.30 | 700 |
| Adult outpatient olanzapine 7.5 mg (Attia 2019 titration) | 16.7 | +0.13 | 18.0 | 3.55 | 2.54 | −0.06 | 112 |
| Adult outpatient placebo (Attia 2019 comparator) | 16.7 | +0.04 | 17.4 | 3.79 | 2.62 | −0.06 | 112 |
| Fluoxetine 60 mg after inpatient weight restoration (Walsh 2006) | 16.7 | +1.11 | 19.7 | 3.46 | 1.46 | −0.17 | 448 |
| Transdermal estradiol 100 µg/day, adolescent (Misra 2011) | 17.4 | +0.06 | 19.3 | 3.80 | 1.52 | −0.09 | 548 |
| Teriparatide 20 µg/day, adult (Fazeli 2014) | 18.0 | 0 | 18.0 | 3.90 | 3.34 | +0.55 | 182 |
| Risedronate 35 mg/week, adult (Miller 2011) | 18.0 | 0 | 18.0 | 3.90 | 3.34 | +0.11 | 365 |
| Oral contraceptive, adult (Grinspoon 2002) | 18.0 | 0 | 18.0 | 3.90 | 3.34 | −0.07 | 274 |
| Binge/purge subtype, untreated | 15.5 | 0 | 15.5 | 3.90 | 4.31 | −0.37 | 365 |

Calibration (51/51 checks, full table in [`an_calibration.csv`](an_calibration.csv)):
Lock 2010 FBT/AFT remission 52/30 % (observed 42/23 %) at end of treatment and
56/28 % (49/23 %) at follow-up; Attia 2019 olanzapine − placebo BMI slope
0.16/month (0.164); Walsh 2006 fluoxetine − placebo maintenance +0.7 points
(−5, n.s.); StRONG higher-calorie refeeding stable 2.5 days earlier (LOS −4.0,
−6.1 to −1.9); Krahn 1993 40 % of regained weight as fat (48 %); Misra 2011
E2 − placebo Z-score +0.11 at 18 months (+0.21); Fazeli 2014 teriparatide
+5.5 % spine BMD at 6 months (+6.0 %); Miller 2011 risedronate +2.9 % (+3 %).
Weak passes: Attia placebo BMI slope 0.19/month is twice the observed 0.095,
FBT remission sits at the top of its band, and the E2 effect at the bottom of its band.

## 4. Shiny dashboard — 10 tabs

`an_shiny_app.R` sources `an_sim.R`, so it always runs the validated model
(plain `shiny` + `ggplot2`; no shinydashboard/DT dependency).

1. **Patient profile** — presenting state; drive and consolidated change.
2. **Energy & body composition** — BMI, intake and energy balance.
3. **Neuroendocrine** — leptin (1.85 ng/mL line), estradiol, IGF-1, cortisol, free T3.
4. **Drug PK** — olanzapine, fluoxetine, norfluoxetine (ng/mL) and SERT occupancy.
5. **Refeeding safety** — phosphate, potassium, magnesium; QTc.
6. **Bone** — BMD Z-score; P1NP and CTX relative to norm.
7. **Clinical endpoints** — days to medical stability, %mBMI ≥ 95 and menses; phosphate nadir; remission.
8. **Scenario comparison** — any subset of the 16 scenarios on one variable.
9. **Virtual trials** — re-runs Lock 2010 and Attia 2019 on demand.
10. **About**.

The sidebar overrides presenting BMI, severity, age group, subtype, illness
duration and therapy responsiveness, and adds prophylaxis, olanzapine,
fluoxetine, transdermal E2, teriparatide, risedronate, an oral contraceptive
or smoking to any scenario.

## 5. How to run

```r
# install.packages(c("mrgsolve", "dplyr", "ggplot2", "shiny"))
setwd("anorexia-nervosa")
source("an_sim.R")
mod <- an_load_model()
out <- an_run(mod, "inpatient_hcr")          # one prebuilt scenario
source("an_validation.R")                     # 51 checks -> an_calibration.csv
shiny::runApp("an_shiny_app.R")               # dashboard
```

## 6. Known simplifications

* The presenting patient is weight-stable, so the weight-stable intake is
  high (~2,000 kcal/day at BMI 14) because it has to cover compulsive
  exercise. Patients still losing weight at admission are not represented.
* Psychopathology is one drive variable (EDE-Q global ≈ 4.8 × drive).
  Obsessionality, anxiety and depression are not separate.
* Fluoxetine and olanzapine potencies are fitted to trial outcomes. The
  fluoxetine "nutritional gate" is kept as a hypothesis, but with an almost
  zero effect, because Walsh 2006 found no benefit even after restoration.
* Variability in the virtual populations covers severity, presenting %mBMI,
  therapy responsiveness and meal-plan adherence. Dropout is not modelled.
* Mortality and length of stay are not simulated.

## 7. Disclaimer

Educational and research use only. The model is not validated for clinical
decision-making and **nothing in it is a refeeding protocol**. Refeeding a
severely malnourished patient is an inpatient medical procedure that needs
specialist eating-disorder care and mandatory electrolyte monitoring.
