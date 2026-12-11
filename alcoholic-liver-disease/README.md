# Alcohol-associated liver disease (ALD) — QSP model

[![QSP map](ald_qsp_model.png)](ald_qsp_model.svg)

**Version 2.0 — rebuilt and validated on 2026-12-11.**
See [`ald_validation_report.md`](ald_validation_report.md) for what was wrong with
version 1, what was changed, and the seven calibration targets the model still does not
reach.

---

## What this model is

A quantitative systems pharmacology model of alcohol-related liver disease, from
sustained drinking through steatosis and fibrosis to severe alcohol-associated hepatitis,
written as **41 ordinary differential equations in days**. Within-day ethanol kinetics are
handled by a separate hour-scale sub-model, so hours and days are never mixed inside one
ODE system.

The model covers:

- **Ethanol disposition** — Widmark distribution, Michaelis–Menten elimination, CYP2E1
  induction and de-induction, the microsomal route as the source of reactive oxygen
  species, acetaldehyde exposure and the ALDH2\*2 variant
- **Oxidative stress** — glutathione turnover and depletion, reactive oxygen species from
  both ethanol oxidation and the respiratory burst of activated phagocytes
- **Gut–liver axis** — ethanol-induced loss of barrier integrity, portal endotoxin,
  hepatic clearance that falls with liver function
- **Innate immunity** — macrophage activation, TNF-α, NLRP3-dependent IL-1β, CXCL8,
  hepatic neutrophil infiltration, blood neutrophil counts, immune paresis
- **Parenchyma** — hepatocyte death and renewal, progenitor/ductular expansion,
  **regenerative capacity as a slow state** that a scarred liver does not have, and
  **hepatocellular function separate from hepatocyte mass** (the HNF4α-dependent
  synthetic failure of alcohol-associated hepatitis)
- **Fibrosis and portal pressure** — stellate cell activation, collagen deposition and
  degradation under TIMP control, HVPG
- **Laboratory variables as states** — ALT and AST (with the AST/ALT ratio emerging from
  hepatocyte ALT content rather than being imposed), bilirubin split into a fast pool and
  the albumin-bound delta fraction, clotting factor activity → INR, albumin, creatinine
  and established renal injury
- **Drug PK/PD** — prednisolone (two compartments, concentration-dependent protein
  binding, an effect site for the genomic lag, and a cumulative exposure index that
  downregulates the receptor while leaving immunosuppression behind), N-acetylcysteine,
  pentoxifylline, anakinra (clearance scaled to renal function), canakinumab, filgrastim
- **Outcomes** — cumulative hazards for liver failure, serious infection and
  infection-related death, all gated by the loss of effective liver function

---

## Files

| File | Description |
|------|-------------|
| `ald_mrgsolve_model.R` | the model: 41 ODE states, 14 scenarios, virtual trials, 60 calibration targets |
| `ald_calibration.csv` | the calibration table, one row per target, written by the model run |
| `ald_shiny_app.R` | 10-tab dashboard; sources the model file, so there is one copy of the equations |
| `ald_qsp_model.dot` / `.svg` / `.png` | mechanistic map, 294 nodes in 13 clusters |
| `ald_references.md` | 88 PubMed references, every PMID verified |
| `ald_validation_report.md` | the 2026-12-11 validation |

---

## Patients are generated, not typed in

There is no "severe hepatitis" patient written into `$INIT`. A patient is produced by
running the model through the drinking history that produces the phenotype — years of
habitual intake at a given susceptibility, then a recent escalation — and the admission
laboratory values are model output:

```r
source("ald_mrgsolve_model.R")
a <- run_course(mod, su = 1.3, sf = 3.5, chronic = 140, years = 15,
                escal = 185, edays = 12)
a$admit_row[, c("ALT", "AST", "TBILI", "INR", "ALB", "CRE", "MELD", "DF")]
```

Treatment then starts from that admission state, with real dosing events:

```r
s <- run_scenario(a, "PRED", days = 180)       # prednisolone 40 mg/day for 28 days
arm_summary(s, a$par$AGE)                       # Lille score, survival, infection
```

---

## Treatment scenarios

| # | Scenario |
|---|----------|
| S01 | Continued drinking, no treatment |
| S02 | Abstinence and supportive care |
| S03 | Prednisolone 40 mg/day for 28 days |
| S04 | Prednisolone with the day-7 Lille stopping rule |
| S05 | Pentoxifylline 400 mg three times a day |
| S06 | Prednisolone + pentoxifylline |
| S07 | Prednisolone + N-acetylcysteine |
| S08 | N-acetylcysteine alone |
| S09 | Anakinra + zinc |
| S10 | Anakinra + pentoxifylline + zinc |
| S11 | Canakinumab 3 mg/kg once |
| S12 | Filgrastim 5 µg/kg twice daily for 5 days |
| S13 | Early liver transplantation |
| S14 | Abstinence, five-year follow-up |

Zinc appears in the scenario names of the trials that used it but has no quantified effect
in the model; those arms are anakinra arms.

---

## Calibration

`ald_calibration.csv` lists all 60 targets with their sources and accepted ranges;
**53 are within range**. They cover ethanol pharmacokinetics, CYP2E1 induction, the
natural history of drinking at different intakes, the baseline of a severe-hepatitis trial
population, STOPAH, the corticosteroid meta-analyses, the Lille model, the
N-acetylcysteine, pentoxifylline, IL-1 blockade and G-CSF trials, early transplantation,
and the pharmacokinetics of each drug.

The treatment ordering the model produces is the one the trials report: a glucocorticoid
beats supportive care at 28 days, the benefit fades while serious infections rise,
pentoxifylline and IL-1 blockade and G-CSF are close to null, and early transplantation
is better than any drug. In version 2 this comes from the mechanisms rather than from an
effect size assigned per arm.

**Seven targets are missed**, all from one cause: the model's patients recover too
completely once they stop drinking, so deaths are concentrated in the first four weeks.
The Lille non-responders in particular do not die the way real non-responders do. This is
set out in §5 of the validation report.

---

## Shiny dashboard

| Tab | Content |
|-----|---------|
| 1 | Patient profile and the drinking history that produced it |
| 2 | Drug exposure, plasma and effect site |
| 3 | Gut–liver axis, inflammation and parenchyma |
| 4 | Clinical endpoints: bilirubin, INR, creatinine, MELD, Maddrey DF, survival, infection |
| 5 | Scenario comparison with a summary table |
| 6 | Biomarkers |
| 7 | Natural history by daily intake |
| 8 | Virtual trial across six arms |
| 9 | The calibration table |
| 10 | About, including what the model does not do |

---

## How to run

```r
install.packages(c("mrgsolve", "dplyr", "tidyr", "ggplot2", "shiny"))

# the model, the virtual trials and the calibration table (about 8 s)
Rscript ald_mrgsolve_model.R

# the dashboard
shiny::runApp("ald_shiny_app.R")
```

```bash
# the mechanistic map
dot -Tsvg ald_qsp_model.dot -o ald_qsp_model.svg
dot -Tpng -Gdpi=150 ald_qsp_model.dot -o ald_qsp_model.png
```

---

## Disclaimer

This model is for research and teaching. It is not a clinical decision tool, and nothing
in it is medical advice or advice about alcohol consumption. Severe alcohol-associated
hepatitis is a life-threatening illness that is managed by clinicians.

*QSP Disease Model Library · hepatology · validated 2026-12-11*
