# Chronic myeloid leukaemia QSP model — validation report

**Date (UTC):** 2026-12-15 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-myeloid-leukemia/` · **Verdict:** FAIL → PARTIAL (v2 rebuild, 38/51 checks; all structural and fitted checks pass, 12 held-out misses and 1 PK miss recorded)

Reproduce with (R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, Graphviz 2.43.0):

```bash
Rscript cml_calibrate.R      # 9 one-target fits, 2 passes on a 400-patient VP (~40 min) -> cml_calibrated_params.rds
Rscript cml_validate.R       # 51 structural / PK / fitted / held-out checks (~3 min) -> cml_validation_results.csv
Rscript cml_shiny_test.R     # every Shiny output under testServer, 5 input states (95/95)
Rscript cml_mrgsolve_model.R # 9 regimens, typical-patient summary table
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("cml_shiny_app.R")'
python3 ../scripts/validate_refs.py cml_references.md
dot -Tsvg cml_qsp_model.dot -o cml_qsp_model.svg && dot -Tpng -Gdpi=150 cml_qsp_model.dot -o cml_qsp_model.png
```

---

## 1. Summary

v1 did not parse. Once four layers of errors were patched it ran, but it had no
physiology to speak of: untreated, normal neutrophils fell from 4·10⁹ to 6·10⁵ in
one month while the leukaemic compartments grew to 10¹⁴¹ cells and became NaN at
day 1,440. On imatinib, the sensitive clone was wiped out by 10 orders of magnitude
in a week and the "resistant" compartment then took over, so the IS was 100 % at
12 months for imatinib, dasatinib and nilotinib. None of the README's response
figures could have come from this code. Only 26 of 60 reference PMIDs were correct.

v2 is a rebuild on the stem-cell hierarchy used by the CML modelling literature
(Michor 2005, Roeder 2006, Tang 2011, Hähnel 2020). Both the untreated chronic
phase and healthy haematopoiesis are exact fixed points. Nine parameters are each
fitted to one first-line trial endpoint on a 400-patient virtual population. 38 of
51 checks pass. The misses share two causes (section 4): the virtual population
has no adherence, response-linked discontinuation or BCR-ABL-independent
resistance, so long-term "MMR by 5 years" is over-predicted for every drug; and the
concentration–effect is steeper than the trials suggest (TOPS, DESTINY).

## 2. What was wrong with v1

### 2.1 It did not parse or compile (four independent errors)

```
Error: improper annotation format   input: y0  = 1e4    : HSC initial count  (parse annotated init block)
invalid class "mrgmod" object: Duplicated model names: y0 y1 ... Cp_asc            ($CMT and $INIT both)
compartment should not be in $CAPTURE: Cp_imt,Cic_imt,Cp_das,Cic_das,Cp_nil,Cic_nil,Cp_asc
error: redefinition of 'capture BCRPCT'   (declared double and capture; also LOG_IS, Resist_frac)
```

The script also called `mod@cmts`, which does not exist in mrgsolve.

### 2.2 Patched, nothing was physiological

| quantity | v1 (patched) | expected |
|---|---|---|
| untreated normal neutrophils, month 1 | 4·10⁹ → 5.8·10⁵ | stable |
| untreated leukaemic cells, month 24 | 1.6·10¹⁴¹, NaN from day 1,440 | chronic phase for years |
| IS at 12 mo, imatinib / dasatinib / nilotinib | 100 % / 100 % / 100 % | median ~0.3 % |
| sensitive LSC after 1 week of imatinib | −10 logs | < 1 log |

Specific causes:

- **Time units mixed.** All rates were per hour, but they were transcribed from per-day sources. For example, the HSC net growth `ay0 − by0 − dy0 = +0.001 /h`, and the "Michor" death rates `d0 = 0.003` are per day in Michor 2005.
- **TKI effects were not rates.** "Kill" terms such as `E_total_sens·x0p` applied a fractional Emax (0.9) as a per-hour rate. That is a 90 %/h kill.
- **Drugs were not dosed.** Doses were converted to a continuous `mg/day ÷ 24` input to `Cp`, and dasatinib had no absorption compartment.
- **Resistance was built in.** Two parallel leukaemic hierarchies were added together. The "sensitive progenitor" compartment had net growth `asp − dsp = +0.02 /h` that drugs could not overcome.
- **Scenarios did not test what they claimed.** The TFR scenario re-initialised from a state that was 100 % leukaemic, and the "T315I" scenario only changed a mutation rate that fed the wrong compartment.

### 2.3 References and map

- Using a title-by-title comparison against PubMed (the shared script could not parse v1's `(year). Title.` format), only **26 of 60 PMIDs were correct**. Wrong ones pointed, for example, to pituitary adenomas in Malta (cited as a bifurcation-analysis paper), house-dust-mite IgE (cited as ENESTnd 5-y), and a silicon-vacancy optics paper (cited as ENESTfreedom).
- The map drew every TKI as *activating* BCR-ABL (`Cimt_ic -> BCR_ABL_act`, normal arrowheads). It labelled nilotinib as a DFG-in binder (it is type II, DFG-out). It drew NK/CTL killing as activation and drew adverse events pointing *into* the drug concentration nodes. It stated "MMR not achieved at 6 mo = failure", whereas ELN 2020 defines failure at 6 months as IS > 10 %.
- With `splines=ortho`, Graphviz dropped all edge labels. Because clusters used `style=filled` with a dark `color`, every cluster rendered as a saturated block with unreadable text.

## 3. v2

### 3.1 Structure (20 ODEs, time in days)

- **PK (8 states).** Imatinib, nilotinib, dasatinib and asciminib are each modelled with one compartment and first-order absorption (depot + central), using literature CL/F and V/F (anchor file I1–I5). Nilotinib bioavailability falls with dose (solubility-limited), calibrated so that 400 BID gives 11.5 % more exposure than 300 BID (Larson 2012). A shared log-normal CL deviation (ω 0.30) is included.
- **PD.** Inhibition is I = C/(C + EC50·SENS) for each drug, combined by Bliss independence. EC50 is an in-vivo total-plasma value, fitted per drug. SENS is a log-normal patient factor shared across drugs. T315I is inhibited only by asciminib, with a 15-fold EC50 shift (an assumption).
- **Leukaemia.** Quiescent (LQ) and cycling (LA) stem cells exchange. Activation slows at low residual burden (FD, KQ), which produces the third, slowest phase of decline and LSC persistence (Chu 2011). Progenitors (LP) and mature granulocytes (LM) follow. TKIs act in three ways:
  - they kill cycling LSC (KT·I);
  - they kill progenitors (KTP·I);
  - they block progenitor output from LSC (EP·I, Michor 2005).

  Quiescent LSC are spared (Graham 2002, Corbin 2011). A T315I subclone (RQ/RA/RP/RM) has identical kinetics.
- **Niche.** Normal HSC and LSC share the niche in a Lotka–Volterra form. KL and the LSC weight α on the normal niche are **derived in `$MAIN`** from the diagnosis state (WBC0, residual Ph⁻ HSC H0, quiescent fraction FQ0). As a result, the untreated chronic phase is an exact fixed point for every patient, and so is healthy haematopoiesis.
- **Normal granulopoiesis.** Normal output (H → PN → MN) carries a G-CSF-like feedback, (total granulocytes)^−3. Normal output is therefore suppressed at diagnosis and recovers as the leukaemic mass falls.
- **Immune window (Hähnel 2020).** An effector Z expands when cycling LSC fall into an intermediate window (KZ). Z is suppressed at high leukaemic load and kills cycling LSC. Without it, treatment-free remission is impossible (check H24).
- **Readouts.** IS % = 100·(LM+RM)/(LM+RM+MN). Ph⁺ marrow % is computed from progenitors. WBC and ANC are also reported.

### 3.2 Calibration (`cml_calibrate.R`, 2 coordinate passes, N = 400, common random numbers)

| parameter | value | target |
|---|---|---|
| KTP | 0.146 /d | ENESTnd imatinib BCR-ABL ≤ 10 % at 3 mo = 67 % |
| EC50_IM | 1.85 mg/L | ENESTnd imatinib MMR at 12 mo = 22 % |
| KQ | 0.043 | ENESTnd imatinib MR4.5 by 5 y = 31 % |
| ω SENS | 0.96 | ENESTnd imatinib CCyR by 12 mo = 65 % (IS ≤ 1 % proxy) |
| EC50_NIL | 0.88 mg/L | ENESTnd nilotinib 300 BID MMR at 12 mo = 44 % |
| EC50_DAS | 0.0058 mg/L | DASISION dasatinib MMR by 12 mo = 46 % |
| EC50_ASC | 0.12 mg/L | ASC4FIRST asciminib 80 mg QD MMR at wk 48 = 67.7 % |
| RZ (median) | 0.55 /d | EURO-SKI MRFS at 6 mo = 61 % |
| ω RZ | 3.7 | EURO-SKI MRFS at 24 mo = 50 % |

**Inputs, not fits:**

- PQA = 0.0057 /d, the Tang 2011 second slope.
- Between-patient CVs of KTP (0.35) and PQA (0.67), taken from Tang's slope SDs.
- KM = 1 /d, from Michor 2005.
- PK constants.

ITT endpoints use a constant discontinuation hazard per trial arm (ENESTnd: 50 % of imatinib and 60 % of nilotinib patients still on drug at 5 y; DASISION: 63 % / 61 %). Patients off drug count as non-responders.

Weak points:

- ω RZ = 3.7 means immune responsiveness is effectively bimodal. That matches Hähnel's "immune landscapes", but it is identified from only two survival points.
- In the first pass, ω SENS could not bring ITT "MMR by 5 y" down to 60 % (the floor is ~63 % even at ω = 4). That target was therefore moved to the held-out set and replaced by CCyR at 12 mo.
- The fitted EC50s are exposure-scaled potencies. The 300-fold spread between dasatinib and imatinib is partly an exposure difference (dasatinib Cavg ≈ 17 ng/mL vs imatinib ≈ 1,170 ng/mL).

## 4. Scorecard — 38 / 51

| group | pass |
|---|---|
| Structural (S1–S8) | 8 / 8 |
| PK (P1–P8) | 7 / 8 |
| Fitted anchors (A1–A9) | 9 / 9 |
| Held-out (H1–H26) | 14 / 26 |

**Structural checks that pass:**

- The chronic-phase fixed point drifts by 4·10⁻¹¹ over 10 y, including at WBC 12/400 and with H0, FQ0, FR0 and RZ variants. The healthy fixed point drifts by 1·10⁻¹¹.
- A single cycling LSC at 10⁻⁶ re-invades a healthy marrow.
- No negative states occur in any of the 9 regimens.
- PK mass balance AUC·CL/(F·dose) = 1.000 for all 4 drugs.
- Imatinib 200 → 800 mg gives a monotone dose–response.
- A 1 % T315I subclone is selected on imatinib: it makes up 88 % of LSC at 2 y, and the IS is 100 % at 5 y.

**PK:**

- Imatinib trough 732 ng/mL vs the IRIS day-29 mean of 979 (−25 %); t½ 16.8 h.
- Nilotinib 400 BID Cmin 1,060 vs 1,025 ng/mL; exposure ratio 400/300 BID 1.11.
- Dasatinib t½ 3.5 h; asciminib t½ 12.3 h. Asciminib 40 mg BID and 80 mg QD give the same AUC.

**Held-out checks that pass:**

- Second slope 0.0053 /d vs Tang 0.0057 ± 0.0038 and Michor 0.008.
- Nilotinib EMR 85.5 % vs 91 %.
- Nilotinib CCyR 82.5 % vs 80 %.
- Nilotinib 400 BID MMR12 49 % vs 43 %.
- DASISION imatinib MMR12 24 % vs 28 %.
- MR4.5 by 5 y: nilotinib 49 % vs 54 %, dasatinib 49 % vs 42 %, imatinib (DASISION) 35 % vs 33 %.
- TOPS 800 mg MMR12 43 % vs 46 %.
- CHR at 3 mo 96 %.
- DESTINY MR4 cohort recurrence on half dose 0 % vs 2 %.
- TFR fails without immune control (MRFS24 5 %).
- T315I is insensitive to imatinib.

### The misses

1. **H9/H10/H12 — MMR by 5 y is over-predicted for every drug: imatinib 78 vs 60 %, nilotinib 89 vs 77 %, dasatinib 90 vs 76 %.** At 12 months the model is right (A2, A5, A6, H7). It is wrong in the long tail. In the trials, patients who never reach MMR are enriched among those who stop treatment, are non-adherent, or carry kinase-domain mutations. The virtual population has no adherence variability, and its discontinuation is independent of response. It also has no BCR-ABL-independent resistance, and T315I carriers are off by default (FR0 = 0). The same cause explains **H8** (dasatinib CCyR 86 vs 77 %). **Use the model for 12-month landmarks and for relative comparisons between drugs, not for absolute 5-year cumulative rates.**
2. **H17 — TOPS dose effect too large: 800 − 400 mg = +21 pp vs +6 pp (NS).** The calibrated concentration–effect is steep. It has to be, so that the 22 → 68 % MMR range across drugs is reachable (a saturating I in the first attempt capped imatinib at 29 %). The TOPS 800 mg arm also had substantial dose reductions, which the model does not apply.
3. **H21 — DESTINY MMR-not-MR4 cohort: 1.3 % vs 19 % recurrence on half dose.** After 4 years, the residual disease in the model is driven by slow activation of quiescent LSC, so halving the dose barely moves IS. The trial shows that patients in shallower responses still depend on full TKI pressure. The MR4-cohort check (H20) passes, so the model reproduces only half of the DESTINY contrast.
4. **H22/H23 — STIM: MRFS at 12 mo 72 % vs 41 %; 53 % vs > 85 % of relapses within 6 months.** In the model, deeper responses always predict better TFR, and relapses from very deep levels are slow because regrowth must pass through quiescent-LSC activation. The STIM cohort was deeper than EURO-SKI but relapsed more and faster. That difference is not explained by depth alone (shorter imatinib exposure, an older assay and patient selection all differ). **TFR predictions outside EURO-SKI-like eligibility are unreliable.**
5. **H1 — first slope over months 3–6 is 0.0125 /d vs 0.05.** The model's first phase is front-loaded. Its steepest 60-day slope is 0.057 /d (days 36–96), which is inside Tang's 0.052 ± 0.018, and by month 3 the typical patient is already in the second phase (IS 3.5 %). The check was defined before the run, so it is recorded as a miss.
6. **H15 — ASC4FIRST imatinib stratum MMR at wk 48: 20.5 % vs 40.2 %.** The same drug and dose gave 22 % in ENESTnd (fitted) and 40 % in ASC4FIRST. One model cannot match both, and the difference reflects trial era and population.
7. **H19 — imatinib grade 3–4 neutropenia 0 % vs 14–20 %.** Normal granulopoiesis in the model is suppressed only by leukaemic feedback. Imatinib's direct myelosuppression of normal progenitors (KIT/PDGFR, off-target) is not modelled, and the G-CSF-like feedback keeps the ANC above 1.0 in every virtual patient.
8. **H25 — T315I on asciminib 200 mg BID: MMR by 96 wk 74 % vs 48.9 %.** The trial population was heavily pre-treated; ponatinib-naive patients reached 68.4 %, close to the model. The 15-fold T315I EC50 shift is an assumption.
9. **P4 — nilotinib 400 BID Cmax 1,320 vs 2,161 ng/mL.** With the literature CL/F (27 L/h), a one-compartment model cannot give both the reported Cmin and Cmax. The Cmin, which drives the time-averaged PD, matches.

**Limits the checks do not test:**

- Accelerated/blast phase and clonal evolution are drawn in the map but not modelled.
- Bosutinib and ponatinib appear in the map only.
- Adverse events (pleural effusion, QTc, vascular events) are not modelled.
- With the typical immune parameters, a T315I subclone at 10⁻⁴ of LSC is held at IS ≈ 0.01 % for 8 years by the immune window. That is a model prediction, not a validated behaviour.

## 5. App, map and references

- **Shiny.** The app was rewritten to `source()` the model, the virtual-population helpers and the calibrated parameters; v1 carried a private copy of its own, different model and needed `shinydashboard`/`plotly`. It has 8 tabs: patient profile, PK, PD / target engagement, clinical endpoints, scenario comparison, biomarkers & cells, virtual population / TFR, and validation. All 95 outputs render under `testServer` in 5 input states. In headless Chromium after launch, all 8 tabs show 0 output errors and 0 page errors. One bug was fixed along the way: storing the VP ω as `attr(mod, "omega")` overwrote mrgsolve's own `omega` slot, so it is now `vp_omega`.
- **Map.** These semantic errors are fixed:
  - TKIs ⊣ BCR-ABL (6 edges).
  - Nilotinib and ponatinib are type II binders.
  - T315I/E255K/Y253H ⊣ drug binding.
  - AKT ⊣ FoxO3a, and NK/CTL/perforin ⊣ leukaemic cells.
  - Adverse events now come *from* the drugs.
  - The ELN 2020 failure definitions are corrected.

  PK labels now match the model values. Two isolated nodes were connected. A v2 ODE-model cluster (12 nodes, 18 edges) was added. The layout changed to `splines=spline, newrank=true`, and clusters now carry explicit `fillcolor`. The map has 183 nodes, 13 clusters and 233 edges, re-rendered to SVG and 150-dpi PNG.
- **References.** Rebuilt to 78 entries; all 78 were verified against PubMed E-utilities, with titles taken from PubMed. Each entry is tagged as an input, fitted, held-out or structural source; see also `cml_validation_anchors.csv`.
