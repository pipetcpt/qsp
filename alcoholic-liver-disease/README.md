# Alcohol-related liver disease (ALD) — QSP model

[![QSP map](ald_qsp_model.png)](ald_qsp_model.svg)

**Version 2.0 (validated 2026-12-11).** See
[`ald_validation_report.md`](ald_validation_report.md) for what was wrong with
v1, what changed, and the calibration result.

---

## What this model is

A mechanistic model of alcohol-related liver disease that runs the whole arc in
one system of equations, in hours:

```
ethanol → ADH / CYP2E1 → acetaldehyde + ROS
       → gut permeability → portal endotoxin → Kupffer cells
       → TNF / IL-1β / CXCL8 → neutrophil infiltration
       → hepatocyte death ⇄ regeneration → stellate cells → fibrosis
       → bilirubin, INR, albumin → MELD / Maddrey DF / Lille
       → competing hazards of liver failure and infection
```

Three design rules separate v2 from the first version:

1. **The alcohol-free liver is an exact fixed point.** Every disease term is
   written as a deviation from its own baseline, so with no ethanol and no drug
   the derivative vector is identically zero (measured drift over a year:
   0.000 %).
2. **Nothing is typed in.** Alcohol is given as drinks — real `ev()` events in
   grams at the hours they are drunk — and every drug at its label dose.
   Severe alcohol-associated hepatitis is *generated* by ten years of heavy
   drinking followed by four months of much heavier drinking and the week of
   abstinence with which such patients reach hospital.
3. **Outcomes are the published formulas on model output.** MELD, Maddrey's
   discriminant function, the Glasgow score and the Lille model are computed
   from simulated bilirubin, INR, albumin and creatinine, and 90-day mortality
   is a survival ODE with two hazards rather than a fitted curve.

---

## Files

| File | Description |
|------|-------------|
| `ald_mrgsolve_model.R` | The model (34 ODE states), 11 scenarios, a virtual STOPAH trial and the 50-target calibration |
| `ald_calibration.csv` | The calibration table, one row per target, with source, range, model value and pass/fail |
| `ald_shiny_app.R` | 9-tab dashboard; it reads the model out of the R file above, so there is only one set of equations |
| `ald_qsp_model.dot` / `.svg` / `.png` | Mechanistic map, 11 clusters |
| `ald_references.md` | 102 references, every PMID verified against PubMed |
| `ald_validation_report.md` | The validation record for this directory |

---

## The 34 ODE states

| Group | States |
|-------|--------|
| Ethanol disposition | `ETOH_G`, `ETOH`, `AA`, `CYP` |
| Gut barrier | `PERM`, `LPS` |
| Oxidative stress | `ROS`, `GSH` |
| Innate immunity | `KC`, `TNF`, `IL1B`, `CXCL8`, `ANC`, `PMN` |
| Parenchyma | `STEAT`, `HEP`, `HSC`, `COL` |
| Laboratory | `ALT`, `AST`, `BILI`, `CF`, `ALB` |
| Drug PK | `PRED_G/C`, `PTX_G/C`, `NAC_C`, `GCSF_S/C`, `ANK_S/C` |
| Outcome | `IMM`, `SURV`, `INFEC` |

### The three loops that make the disease

- **The flare switch.** Hepatocyte death feeds back on Kupffer cells through a
  steep DAMP term (Hill 4 in the dead fraction). Below the threshold a heavy
  drinker is compensated — fatty liver, AST ~110 U/L, bilirubin ~2 mg/dL. Above
  it the system jumps to a self-sustaining inflammatory state that **does not
  resolve when drinking stops**, which is why these patients present weeks
  after their last drink and need treatment.
- **Cytokine cholestasis.** Bilirubin excretion is divided by a TNF-driven
  term, so jaundice develops without needing implausible hepatocyte loss —
  the model reaches bilirubin 16 mg/dL with 70 % of hepatocytes still viable.
- **Competing hazards.** Liver-failure hazard rises exponentially with MELD;
  infection hazard rises with an immune-paresis state that builds during
  corticosteroid exposure and decays over weeks afterwards. The 28-day
  corticosteroid benefit and its disappearance by 90 days (STOPAH) therefore
  come out of the model instead of being assumed.

---

## Scenarios

| # | Scenario |
|---|----------|
| S01 | Continued drinking, no treatment |
| S02 | Abstinence + supportive care |
| S03 | Prednisolone 40 mg daily × 28 days |
| S04 | Prednisolone + N-acetylcysteine (5-day protocol, Nguyen-Khac 2011) |
| S05 | Pentoxifylline 400 mg three times daily × 28 days |
| S06 | G-CSF 5 µg/kg every 12 h × 5 days (Singh 2014) |
| S07 | Anakinra 100 mg daily × 14 days + zinc (Gawrieh 2024) |
| S08 | Prednisolone + G-CSF |
| S09 | N-acetylcysteine alone |
| S10 | Prednisolone while drinking continues |
| S11 | Prednisolone with renal failure (creatinine 2.5 mg/dL) |

A virtual trial of 60 patients — each with their own drinking history, flare
intensity, regenerative capacity, corticosteroid sensitivity, age and
creatinine — reproduces the STOPAH design: placebo, prednisolone and
pentoxifylline arms run from each patient's own presenting state, analysed in
those with Maddrey DF ≥ 32.

---

## Calibration

50 targets with named sources and acceptance ranges, written to
`ald_calibration.csv` each run. The domains are ethanol PK, drug PK and PD,
natural history, the presenting laboratory picture, and trial endpoints
(STOPAH 28- and 90-day mortality and the infection penalty, the Lille model,
Nguyen-Khac, Gawrieh, Singh/Engelmann, abstinence versus continued drinking).
The validation report lists every miss and why it was left in place rather
than tuned away.

---

## Running it

```bash
# the model, the scenarios, the virtual trial and the calibration (~25 min)
Rscript ald_mrgsolve_model.R

# the dashboard
Rscript -e "shiny::runApp('ald_shiny_app.R')"

# the map
dot -Tsvg ald_qsp_model.dot -o ald_qsp_model.svg
dot -Tpng -Gdpi=150 ald_qsp_model.dot -o ald_qsp_model.png
```

R packages: `mrgsolve`, `dplyr`, `tidyr`, `ggplot2` (and `shiny` for the app).

---

## Disclaimer

Research and teaching model. It is not a clinical decision tool, and nothing in
it is advice about alcohol consumption or about treating liver disease. Severe
alcohol-associated hepatitis is a life-threatening illness managed by
clinicians.
