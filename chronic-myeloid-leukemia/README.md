# Chronic Myeloid Leukemia (CML) — QSP Model (v2)

> Originally added 2026-06-20 · **re-validated and rebuilt 2026-12-15** (Claude Code · `claude-opus-5-5`).
> Verdict FAIL → PARTIAL: 38/51 checks pass. See [`cml_validation_report.md`](cml_validation_report.md).

[![CML QSP Model Map](cml_qsp_model.png)](cml_qsp_model.svg)

## Disease in one paragraph

CML is a clonal myeloproliferative neoplasm defined by the Philadelphia chromosome, t(9;22)(q34;q11). The translocation produces the *BCR::ABL1* fusion, and the p210 tyrosine kinase it encodes drives expansion of the myeloid compartment (WBC often 50–200 ×10⁹/L at diagnosis). ABL tyrosine-kinase inhibitors (TKIs) changed the prognosis. Response is tracked by BCR::ABL1 transcripts on the International Scale (IS), with these ELN 2020 milestones:

- IS ≤ 10 % at 3 months
- MMR, IS ≤ 0.1 %
- MR4, IS ≤ 0.01 %
- MR4.5, IS ≤ 0.0032 %

Quiescent leukaemic stem cells (LSC) are not killed by TKIs and persist even in deep remission. About half of patients with a sustained deep response can nevertheless stop treatment (treatment-free remission, TFR). This is thought to depend on immune control of the residual LSC.

## Files

| file | content |
|---|---|
| `cml_mrgsolve_model.R` | v2 model: 20 ODEs in days, dosing helper `tki()`, 9 regimens, `run_cml()` |
| `cml_vp.R` | virtual-population helpers: VP generation, ITT metrics, TFR (`vp_tfr`) and DESTINY (`vp_destiny`) designs |
| `cml_calibrate.R` → `cml_calibrated_params.rds` | 9 one-target fits on a 400-patient VP |
| `cml_validate.R` → `cml_validation_results.csv` | 51 checks: 8 structural, 8 PK, 9 fitted, 26 held-out |
| `cml_validation_anchors.csv` | every input, fit and held-out number, with its source PMID |
| `cml_shiny_app.R`, `cml_shiny_test.R` | 8-tab dashboard that sources the model; smoke test (95/95 outputs) |
| `cml_qsp_model.dot/.svg/.png` | mechanistic map: 183 nodes, 13 clusters, including the v2 ODE layer |
| `cml_references.md` | 78 references, all PMIDs verified against PubMed |

```bash
Rscript cml_mrgsolve_model.R                               # typical-patient table, 9 regimens
Rscript cml_validate.R                                     # ~3 min
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("cml_shiny_app.R")'
```

## Model structure

- **PK.** Imatinib 400 mg QD, nilotinib 300 mg BID, dasatinib 100 mg QD and asciminib 80 mg QD (or 200 mg BID for T315I) are each a one-compartment model with first-order absorption. CL/F and V/F come from population PK. Nilotinib bioavailability is solubility-limited and falls with dose.
- **PD.** Inhibition is I = C/(C + EC50·SENS) per drug, combined by Bliss independence. TKIs kill cycling LSC and progenitors and block progenitor output. Quiescent LSC are spared.
- **Stem cells.** Quiescent and cycling LSC share a niche with normal HSC. Activation of quiescent LSC slows at low burden, which gives the triphasic decline (Michor 2005; Tang 2011). Untreated chronic phase and healthy haematopoiesis are both **exact fixed points**.
- **Normal granulopoiesis.** It has G-CSF-like feedback, so normal cells re-emerge as the leukaemic mass falls. IS % = leukaemic / all mature granulocytes.
- **T315I subclone.** It has the same kinetics as the main clone and responds only to asciminib (assumed 15× EC50 shift).
- **Immune window.** Effectors expand when residual LSC sit in an intermediate range and kill cycling LSC (Hähnel 2020). This is what makes TFR possible.

## What the model reproduces, and what it does not

Fitted, one target per parameter (all within ±4 pp):

| endpoint | target | model |
|---|---|---|
| ENESTnd imatinib IS ≤ 10 % at 3 mo | 67 % | 65.5 % |
| ENESTnd imatinib MMR at 12 mo | 22 % | 22.5 % |
| ENESTnd imatinib CCyR by 12 mo | 65 % | 66 % |
| ENESTnd imatinib MR4.5 by 5 y | 31 % | 32 % |
| ENESTnd nilotinib MMR at 12 mo | 44 % | 44.5 % |
| DASISION dasatinib MMR by 12 mo | 46 % | 46 % |
| ASC4FIRST asciminib MMR at wk 48 | 67.7 % | 68.2 % |
| EURO-SKI MRFS at 6 / 24 mo | 61 / 50 % | 57.6 / 49.8 % |

**Held-out, passing (14/26):**

- second-phase slope (0.0053 /d vs Tang 0.0057)
- nilotinib EMR, CCyR and 400 BID MMR
- DASISION imatinib MMR
- MR4.5 by 5 y for nilotinib, dasatinib and imatinib
- TOPS 800 mg MMR at 12 mo
- CHR at 3 mo
- DESTINY MR4 cohort on half dose
- TFR failing without immune control
- T315I insensitivity to imatinib

**Held-out, missing.** Details are in the report.

- Cumulative MMR by 5 y is 12–18 pp too high for every drug: there is no adherence, no response-linked discontinuation and no BCR-ABL-independent resistance in the virtual population.
- The imatinib dose effect is too steep (TOPS).
- Half-dose recurrence in the DESTINY MMR-not-MR4 cohort is under-predicted.
- STIM TFR is over-predicted, and relapses are too slow.
- Imatinib neutropenia is absent: there is no off-target myelosuppression in the model.
- ASC4FIRST imatinib-stratum MMR is 40 % in the trial vs 22 % in ENESTnd; the model matches ENESTnd.
- T315I response to asciminib 200 mg BID is over-predicted against a pre-treated population.

**Use it for:** 12-month landmarks, relative comparisons between TKIs, the shape of the response curve, and TFR in EURO-SKI-like populations.
**Do not use it for:** absolute 5-year cumulative rates, dose-reduction decisions in MMR-level responders, or TFR in cohorts deeper than EURO-SKI.

## Scenarios (`cml_regimens`)

Untreated · imatinib 400 mg QD · imatinib 800 mg/d · nilotinib 300 mg BID · dasatinib 100 mg QD · asciminib 80 mg QD · asciminib 200 mg BID (T315I) · imatinib 5 y then stop (TFR) · imatinib 4 y then half dose (DESTINY).

Typical patient (WBC 80, SENS 1):

| regimen | IS 3 mo | IS 12 mo | IS 5 y |
|---|---|---|---|
| imatinib 400 | 3.5 % | 0.37 % | 0.004 % |
| nilotinib 300 BID | 0.88 % | 0.13 % | 0.0015 % |
| dasatinib 100 | 0.82 % | 0.13 % | 0.0015 % |
| asciminib 80 QD | 0.25 % | 0.041 % | 0.0005 % |

## v1 → v2

v1 (2026-06-20) did not parse. Patched, it was not physiological:

- Rates taken from per-day sources were run as per-hour rates.
- An Emax fraction was used as a per-hour kill rate.
- Leukaemia reached 10¹⁴¹ cells and then NaN.
- IS was 100 % on every TKI.
- 34 of 60 reference PMIDs were wrong or could not be matched.

See section 2 of the validation report.
