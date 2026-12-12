# Barrett's Esophagus (BE) — QSP model v2

Quantitative systems pharmacology model of Barrett's esophagus and its progression to
esophageal adenocarcinoma (EAC), linking acid-suppressant and aspirin pharmacology to
reflux, mucosal inflammation, and patient-level progression through NDBE → LGD → HGD →
EAC, with radiofrequency ablation (RFA), endoscopic resection (EMR) and antireflux surgery.

**Validated 2026-12-12** (Claude Code, `claude-opus-5-5`): v1 never compiled and, once
patched, gave every patient an invasive cancer; v2 is a rebuild that passes 60/63
calibration checks. See [`be_validation_report.md`](be_validation_report.md).

| Deliverable | File |
|---|---|
| Mechanistic map | [`be_qsp_model.dot`](be_qsp_model.dot) · [`.svg`](be_qsp_model.svg) · [`.png`](be_qsp_model.png) (125 nodes, 11 clusters) |
| mrgsolve model, scenarios, validation | [`be_mrgsolve_model.R`](be_mrgsolve_model.R) |
| Shiny dashboard (8 tabs) | [`be_shiny_app.R`](be_shiny_app.R) |
| References (60, all PMIDs verified) | [`be_references.md`](be_references.md) |
| Calibration table / scenarios | [`be_calibration.csv`](be_calibration.csv) · [`be_scenarios.csv`](be_scenarios.csv) |

## Run

```r
# full run: 11 scenarios + 63 calibration checks (~35 s)
Rscript be_mrgsolve_model.R
# interactive
shiny::runApp("be_shiny_app.R")
```

Requires R with mrgsolve, dplyr, ggplot2 and shiny.

## Model structure (30 ODE states, time in days)

1. **Drug PK/PD.** Esomeprazole (CYP2C19-dependent clearance; covalent inactivation of the
   active proton-pump pool, recruitment of resting pumps, resynthesis t½ 54 h), vonoprazan
   (reversible block through an effect compartment) and aspirin (irreversible acetylation of
   mucosal COX). Intragastric pH>4 holding time follows from the remaining acid output.
2. **Reflux.** Oesophageal acid exposure and bile reflux both fall with gastric acidity
   (refluxate volume falls when the stomach secretes less, Champion 1994); fundoplication
   lowers both mechanically.
3. **Mucosa.** Injury (acid + bile) → inflammation → PGE2 (COX-dependent). Gastrin rises with
   acid suppression; a trophic gastrin effect can be switched on as a hypothesis.
4. **Histology.** Probabilities of NDBE, LGD, HGD, intramucosal cancer, invasive EAC, and early
   and stable remission after ablation. Forward rates scale with the drive
   D = 0.10 + 0.45·inflammation + 0.45·PGE2 and with sex, age, smoking, segment length and
   individual frailty.

Long simulations use day-averaged drug effects computed from a 10-day explicit-dosing run
of the same model.

## Scenarios (reference patient, 10 years)

| Scenario | HGD/EAC at 10 y |
|---|---|
| NDBE, no acid suppression | 9.2 % |
| NDBE, esomeprazole 20 mg QD / 40 mg BID | 3.2 % / 2.2 % |
| NDBE, + aspirin 300 mg (20 mg QD / 40 mg BID) | 2.0 % / 1.3 % |
| NDBE, vonoprazan 20 mg QD | 2.1 % |
| NDBE, fundoplication at year 1 | 2.8 % |
| Confirmed LGD, surveillance vs RFA ×4 (on 40 mg BID) | 25.7 % vs 4.0 % |
| HGD/IMC, EMR then RFA ×3 | 1.5 % new events |
| HGD under surveillance | EAC 37.9 % |

## Calibration anchors

Hvid-Jensen 2011, Anaparthy 2013, Desai 2012, Duits 2015, Rastogi 2008 (natural history);
Katz 2004, Röhss 2002, Spechler 2006, Jenkins 2015, Kagami 2016, Champion 1994 (pharmacology
and reflux); AIM Dysplasia (Shaheen 2009), SURF (Phoa 2014), Qumseya 2016, Sawas 2018
(ablation); Singh 2014, Zhang 2014, AspECT (Jankowski 2018), Falk 2012, Maret-Ouda 2016
(chemoprevention and surgery).

## Known limitations

- The SURF ablation arm is less durable in the model (CE-IM 63 % vs 88 % at 3 years).
- The model cannot produce the 16–23 % of BE patients with abnormal acid exposure on
  high-dose PPI (no nocturnal acid breakthrough).
- Antireflux surgery comes out equal to PPI, not better; its effect size is an assumption.
- No death from other causes, no surveillance/detection layer, segment length is fixed.

For research and teaching only; not for clinical decisions.
