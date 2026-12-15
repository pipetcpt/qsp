# Chronic pancreatitis QSP model — validation report

**Date (UTC):** 2026-12-15 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-pancreatitis/` · **Verdict:** FAIL → PARTIAL (v2 rebuild; 31/37 checks pass, 6 misses recorded, 5 of them held-out trial anchors)

Reproduce with (R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, Graphviz 2.43.0):

```bash
Rscript cp_validate.R                       # 37 structural / PK / clinical / trial checks (~1 min)
Rscript cp_vp.R                             # trial replications only; CP_FIT=TRUE also refits the 5 parameters
Rscript cp_shiny_test.R                     # every Shiny output under testServer (50/50)
Rscript -e 'options(cp.autorun=TRUE); source("cp_mrgsolve_model.R")'   # 11 scenarios
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("cp_shiny_app.R")'
python3 ../scripts/validate_refs.py cp_references.md          # 68/68
dot -Tsvg cp_qsp_model.dot -o cp_qsp_model.svg
dot -Tpng -Gdpi=150 cp_qsp_model.dot -o cp_qsp_model.png
```

---

## 1. Summary

v1 never compiled, and once patched it could not simulate past day 14. Its
scientific structure had no healthy state, so a rebuild was needed. v2 is a
27-ODE model in days, with these parts:

- aetiology inputs (alcohol, smoking, genetic risk, following TIGAR-O)
- an oxidative stress → acinar injury → cytokine/TGF-β → stellate cell → collagen cascade
- acinar and β-cell mass
- calcification and ductal obstruction
- pancreatic neuropathy and central sensitisation
- PK for tramadol/M1 and pregabalin
- antioxidant repletion, opioid tolerance
- endoscopic and surgical drainage, and resection
- glucose/HbA1c, body weight and vitamin D

The healthy pancreas is an exact fixed point. Disease advances irreversibly
(collagen degradation is saturable) and pain burns out mechanistically: ductal
pressure needs ongoing secretion. Five parameters are fitted, one per trial
anchor. Every other check is structural or held out.

## 2. What was wrong with v1

| # | Defect | Consequence |
|---|---|---|
| 1 | `mread_cache("chronic_pancreatitis", tempdir(), code)` passes model code as a file name; 9 compartments listed in `$CAPTURE` | **never compiled**; the Shiny app embedded a second copy with the same equations |
| 2 | PSC activation `kf_PSC·TGFβ_hill·(TNF+1)` at 0.003/h with a hard `if (PSC > PSC_max)` clamp | at the default severity PSC went 0.10 → 0.82 in 10 days and fibrosis 5 → 43 %; lsoda then chattered on the clamp and **stopped before day 14** (1e6 steps); none of the 2-year scenarios could run |
| 3 | no healthy fixed point | with `SEVERITY = 0` fibrosis still rose (`k_fibrosis·PSC` with basal PSC) and TGF-β decayed toward 0, making `pow()` NaN |
| 4 | ROS self-loop `ROS ← 0.06·SEVERITY·(…+1.5·ROS)` | no fixed point for severity ≥ 2.2 (runaway) |
| 5 | PERT effect `pert_eff` computed but never used in an ODE; `EC50_pert = 500` against duodenal amounts of 10⁴ | PERT changed one `$TABLE` variable and was always saturated |
| 6 | opioids and gabapentin modelled as *decay* of sensitisation states; gabapentin a constant | analgesia mistaken for disease modification; no PK for gabapentinoids |
| 7 | glucose `dG = 0.55·(1−β) − k·β·(G−Gb)` | diverges as β → 0 |
| 8 | "3-compartment" opioid PK was 2-compartment; header claimed 20 ODEs (16) | documentation did not match code |
| 9 | calibration notes cited non-existent papers (Olesen 2013 *Pain* 154:2167; Steer 1995 *Gut* 36:930; Cho 2018 *Gut*; Dominguez-Munoz 2011 *Pancreatology* 11:7) | calibration claims untraceable |
| 10 | references: 19/55 PMIDs correct | see `cp_references.md` header |
| 11 | map: `splines=ortho` hid every edge label; inhibition drawn with normal arrowheads; PERT drawn as relieving pain via CCK, which RCT meta-analysis does not support | — |

## 3. v2 model

Structure and all parameter sources are listed in the header and `$PARAM`
annotations of `cp_mrgsolve_model.R`. Key design decisions:

- **Healthy fixed point by construction.** Basal PSC activation, collagen
  deposition and degradation are derived from `P0`, `C0` and `KCOL`. Drift over
  50 years is exactly 0 (S2).
- **Irreversibility.** Collagen degradation is MMP-limited
  (`VDEG·COL/(KMC+COL)`), so established fibrosis regresses only over decades.
  After cessation, function stabilises or improves slightly (Gullo 1988) but
  does not normalise.
- **Burn-out.** Ductal pressure = obstruction × secretion (`SEC` falls with acinar
  mass), and injury is partly acinar-dependent (`FIA`). Pain therefore declines
  late in the disease while exocrine and endocrine function fail. This matches
  Ammann 1984 qualitatively, but not in size (C6).
- **Fat absorption.** CFA is a Hill function of luminal lipase (endogenous ×
  outflow + PERT × in-vivo efficiency). CFA ≥ 93 % down to 10 % of normal
  lipase output (DiMagno 1973, S4). Faecal elastase depends on acinar mass only,
  so PERT does not change it (S5).
- **Pain.** NRS = Hill(nociception × (1 + central gain × CS)), multiplied by
  (1 − opioid effect) and (1 − placebo in blinded trials). Pregabalin reduces
  central gain; the tramadol + M1 effect wanes with tolerance. PERT has no pain
  pathway (Yaghoobi 2016, S6).
- **Antioxidants** close the gap between baseline capacity `AOX0` and a
  replete ceiling. Benefit is therefore large in deficient patients (Bhardwaj
  cohort: young, idiopathic, India) and near zero in replete alcoholic patients
  (ANTICIPATE). This emerges without a trial-specific parameter (T11, T14).
- **Procedures** are compartments dosed with 1 (patency decays): endoscopy
  (ESWL + stent exchanges for 1 year, `KREE`) and surgical drainage (`KRES`,
  durable). Resection is a pulse that removes gland, acinar mass and
  (islet-enriched) β-cells.
- **Initial conditions.** `HEALTHY0 = 1` derives initial values from the
  parameters. Scenarios set `HEALTHY0 = 0` and start from
  `presenting_state(years)`. S8 guards against the "$MAIN overrides init()"
  bug seen in other library models. `disc_times()` makes the solver stop at
  every switch (S9).

### Fitted parameters (one anchor each, `fit_all()` in `cp_vp.R`)

| Parameter | Value | Anchor |
|---|---|---|
| `EFFP` in-vivo lipolytic efficiency of PERT | 0.099 | Whitcomb 2010: CFA +23.2 pp vs placebo at 72,000 U/meal |
| `EPGB` max. pregabalin inhibition of central gain | 0.73 | Olesen 2011: 36 % pain relief at 3 weeks |
| `PLAC` placebo response | 0.24 | Olesen 2011 placebo arm |
| `KREE` loss of endoscopic patency | 0.0126 /d (t½ 55 d) | Cahen 2007: 32 % relief at 24 months after endoscopy |
| `KBL` β-cell loss rate | 0.0061 /d | Malka 2000: 83 % diabetes 25 years after onset |

The remaining parameters are physiological assumptions (annotated in `$PARAM`)
or PK literature values. The natural-history rates (`KCOL`, `KLOSS`, `KCA`,
`CSMK`) were tuned by hand so that steatorrhoea comes about a decade after onset
and smoking hazard ratios are plausible. C2, C4 and C5 are therefore
**consistency** checks for those rates, not independent tests. `FM1` was set
from the Grond M1 Cmax (P2).

## 4. Results (`cp_validation_results.csv`)

| ID | Type | Check | Model | Target | |
|---|---|---|---|---|---|
| S1 | structural | model compiles; number of ODE compartments | 27 | 27 | PASS |
| S2 | structural | healthy pancreas is a fixed point (50 y, AOX0 = 1 and 0.6) | 0.0e+00 / 0.0e+00 | < 1e-8 | PASS |
| S3 | structural | tramadol mass balance: CL x AUC = F x dose | 75.00 mg | 75 +/- 0.5 | PASS |
| S4 | structural | steatorrhoea only below 10 % lipase output: CFA(10 %) / CFA(5 %) | 93.2 / 86.2 | >= 93 / < 93 | PASS |
| S5 | structural | faecal elastase-1 is blind to PERT; CFA is not | FE1 24 vs 24; CFA 80.9 vs 89.3 | FE1 equal, CFA up | PASS |
| S6 | structural | PERT does not relieve pain | NRS 2.91 vs 2.91 | equal | PASS |
| S7 | structural | HbA1c at FPG 7.0 mmol/L (ADAG relation) | 6.46 | 6.3-6.7 | PASS |
| S8 | structural | scenario from presenting state = continued natural history | 6.4e-10 | < 1e-4 relative | PASS |
| S9 | structural | switch at day 100.5 seen regardless of output grid | 1.1e-10 | < 1e-5 | PASS |
| P1 | PK | tramadol 100 mg: Cmax (ng/mL) / t1/2 (h) | 299 / 5.5 | 250-400 / 5-7 | PASS |
| P2 | PK | O-desmethyltramadol Cmax after 100 mg (ng/mL) | 55 | 35-90 | PASS |
| P3 | PK | pregabalin 150 mg bid: Cavg (mg/L) / Tmax (h) | 2.55 / 1.3 | 2.3-3.4 / 0.7-1.5 | PASS |
| C1 | trial-fit | Malka 2000: cumulative diabetes 25 y after onset (fits KBL) | 83 | 83 +/- 4 % | PASS |
| C2 | clinical | alcoholic CP: median time to steatorrhoea (CFA < 93 %), y | 9.9 | 5-15 | PASS |
| C3 | clinical | exocrine failure precedes diabetes in most patients | 57 % | > 50 % | PASS |
| C4 | clinical | smoking HR for calcification | 3.8 | 2.3-10.5 (obs 4.9) | PASS |
| C5 | clinical | smoking HR for diabetes | 1.8 | 1.2-4.2 (obs 2.3) | PASS |
| C6 | clinical | pain burn-out: NRS halved from 0-5 y peak by year 12 (alcoholic) | 14 % (FE-1 16 vs 58) | >= 50 %, with worse function | **MISS** |
| C7 | clinical | genetic/idiopathic CP progresses more slowly than alcoholic | EPI 16.0 vs 9.9 y | idiopathic later | PASS |
| C8 | clinical | cessation slows exocrine decline over 5 y (FE-1 change) | +37 vs -49 ug/g | quitters better | PASS |
| C9 | clinical | cessation reduces pain at 5 y | NRS 2.4 vs 4.5 | lower in quitters | PASS |
| T1 | trial-fit | Whitcomb 2010: CFA gain, 72,000 U/meal vs placebo (fits EFFP) | 23.2 | 23.2 +/- 1 pp | PASS |
| T2 | trial-held | Thorat 2012: CFA gain, 80,000 U/meal vs placebo | 24.8 | 10.3-18.5 pp (obs 14.4) | **MISS** |
| T3 | trial-fit | Olesen 2011: pain relief on pregabalin, 3 wk (fits EPGB) | 36 % | 36 +/- 2 % | PASS |
| T4 | trial-fit | Olesen 2011: pain relief on placebo (sets PLAC) | 24 % | 24 +/- 2 % | PASS |
| T5 | trial-fit | Cahen 2007: pain relief at 24 mo, endoscopy (fits KREE) | 32 % | 32 +/- 3 % | PASS |
| T6 | trial-held | Cahen 2007: pain relief at 24 mo, surgical drainage | 87 % | 51-91 % (obs 75 %, 95 % CI) | PASS |
| T7 | trial-held | Cahen 2007: mean pain score ratio surgery / endoscopy | 0.53 | 0.30-0.70 (obs 25/51 = 0.49) | PASS |
| T8 | trial-held | ESCAPE 2020: pain relief at 18 mo, early surgery | 87 % | 42-73 % (obs 58 %) | **MISS** |
| T9 | trial-held | ESCAPE 2020: pain relief at 18 mo, endoscopy-first | 87 % | 24-55 % (obs 39 %) | **MISS** |
| T10 | trial-held | ESCAPE 2020: integrated pain ratio early surgery / endoscopy-first | 0.80 | 0.60-0.95 (obs 37/49 = 0.76) | PASS |
| T11 | trial-held | ANTICIPATE: NRS change antioxidant - placebo, 6 mo (replete, alcoholic) | -0.14 | -1.44 to 0.72 (obs -0.36) | PASS |
| T12 | trial-held | ANTICIPATE: NRS change on placebo, 6 mo | -1.52 | -3.0 to -1.0 (obs -1.97) | PASS |
| T13 | trial-held | Bhardwaj 2009: pain-free (NRS < 1) antioxidant - placebo, 6 mo | 0 vs 0 % | >= 8 pp (obs 32 vs 13 %) | **MISS** |
| T14 | trial-held | antioxidant benefit larger when antioxidant-deficient (Bhardwaj vs ANTICIPATE) | -0.91 vs -0.14 NRS | deficient < replete | PASS |
| T15 | trial-held | Malka 2000: diabetes 5 y after distal pancreatectomy | 92 % | 41-73 % (obs 57 +/- 8 %) | **MISS** |
| T16 | trial-held | Malka 2000: diabetes 5 y after pancreatic drainage | 45 % | 10-62 % (obs 36 +/- 13 %) | PASS |

### Misses

- **C6, pain burn-out.** Ammann reported lasting relief in 85 % by a median of
  4.5 years. In the model only 14 % halve their NRS by year 12, although those
  who do have much worse function (FE-1 16 vs 58 µg/g). Burn-out remains
  contested (Mullady 2011 found little). The model's persistent neuropathic and
  central components keep pain up, which sits closer to the modern cohorts.
- **T2, Thorat 2012.** The predicted CFA gain is 24.8 pp against an observed
  14.4 pp. The model uses the same severe-EPI virtual cohort as Whitcomb
  (baseline CFA 57 %). Thorat's baseline CFA was not available in the abstract,
  and a milder Indian cohort with more headroom lost would explain the gap.
  This miss is a cohort-definition limitation.
- **T8/T9, ESCAPE.** Relief is 87 % in both arms against an observed 58 % and
  39 %. The integrated pain ratio, which is the trial's primary endpoint, does
  pass (0.80 vs 0.76). The model over-credits decompression in a cohort selected
  for a dilated duct. The assumption that half the patients stop drinking at
  randomisation also inflates relief in both arms.
- **T13, Bhardwaj "pain-free".** A deterministic NRS never reaches 0 while the
  disease is active, so threshold endpoints such as "pain-free" cannot be
  reproduced. The mechanistic contrast between deficient and replete patients
  does pass (T14).
- **T15, distal pancreatectomy.** Diabetes 5 years after the operation is 92 %
  against an observed 57 %. The islet enrichment of the tail (`RESB = 1.3`) and
  the low β-cell reserve of the virtual surgical cohort are probably both too
  harsh. The drainage arm passes (45 % vs 36 ± 13 %).

## 5. Scenarios (10 years of alcohol + smoking, then 2 years of treatment)

| Scenario | NRS | CFA % | FE-1 | Fibrosis % | β-cell % | HbA1c |
|---|---|---|---|---|---|---|
| Untreated | 4.9 | 92.7 | 56 | 52.5 | 41.6 | 6.33 |
| Alcohol + smoking cessation | 2.7 | 94.7 | 89 | 48.2 | 47.2 | 6.10 |
| PERT 50,000 U/meal + PPI | 4.9 | 93.9 | 56 | 52.5 | 41.6 | 6.33 |
| Pregabalin 300 mg bid | 4.0 | 92.7 | 56 | 52.5 | 41.6 | 6.33 |
| Tramadol 100 mg tid (tolerance) | 3.8 | 92.7 | 56 | 52.5 | 41.6 | 6.33 |
| Antioxidants (replete patient) | 4.7 | 93.0 | 59 | 52.0 | 42.3 | 6.30 |
| Endoscopy (ESWL + stent 1 y) | 4.7 | 93.1 | 59 | 51.8 | 42.7 | 6.28 |
| Surgical drainage (LPJ) | 1.7 | 94.5 | 64 | 51.1 | 43.5 | 6.25 |
| Basal insulin 0.3 U/kg/d | 4.9 | 92.7 | 56 | 52.5 | 41.6 | 5.55 |
| Comprehensive | 0.1 | 95.4 | 95 | 48.0 | 47.5 | 5.44 |
| Hypothetical antifibrotic (50 % PSC block) | 4.9 | 93.0 | 58 | 50.0 | 44.9 | 6.19 |

The hypothetical antifibrotic scenario has no human evidence behind it. Started
after 10 years of disease it barely changes the outcome, because fibrosis is
already established.

## 6. Shiny app and map

- `cp_shiny_app.R` was rewritten to `source()` the validated model; v1 embedded
  a stale copy. It has 7 tabs: patient profile with natural history, PK, PD,
  clinical endpoints, scenario comparison, biomarkers and validation.
  `cp_shiny_test.R` renders 50/50 outputs across 4 input states. The app was
  launched and viewed in headless Chromium with no Shiny errors; the only
  console message is a 404 for the favicon.
- Map: switched to `splines=true` (edge labels now visible) and `rankdir=LR`
  (aspect ratio 3.9:1 → 0.6:1). 28 inhibitory edges now use tee arrowheads.
  The PERT → pain edge is shown dotted grey as "no pain benefit". Pirfenidone,
  nintedanib, losartan and octreotide are flagged "preclinical / no proven
  benefit". A v2 cluster adds cessation, ESWL/stent, surgical drainage, distal
  pancreatectomy, opioid tolerance, the secretion-pressure burn-out loop,
  placebo and antioxidant capacity. The map has 194 nodes and 13 clusters.

## 7. Limitations

- Acute flares (recurrent acute pancreatitis), pseudocysts, biliary stricture,
  pancreatic cancer and total pancreatectomy with islet autotransplantation are
  not modelled.
- Opioid potency (`ECT`, `ECM`, `EOPI`) and tolerance are assumptions; no CP
  trial was used.
- The "Izbicki score" is approximated by mean NRS × 10, so only ratios between
  arms are compared.
- Natural-history rates are hand-tuned (see §3), and the smoking prevalence in
  the virtual cohort (80 %) is an assumption.
