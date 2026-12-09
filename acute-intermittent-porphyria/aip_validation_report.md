# Acute Intermittent Porphyria QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-09 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and executed), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026-06-25) → **v2** (this validation) |
| Verdict | **v1: fail.** The model did not parse or compile. Once patched, its baseline was not a steady state, the PBGD defect had no saturation (so AIP raised ALA and PBG only 2–3-fold), units were mixed in the givosiran and hemin equations, and the attack counter never fired in any scenario. The README's "74 % AAR reduction" was printed text, not model output. The Shiny app embedded a second copy of the model that did not compile either, and 47 of 57 PMIDs were wrong. **v2 passes** the checks below; §4 lists the remaining misses. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was run as shipped, then patched step by step to expose the downstream defects. v2 is `source()`d and run end to end with `Rscript aip_mrgsolve_model.R`, covering 8 scenarios, 4 acute-attack treatments and a 300-patient virtual ENVISION. |
| ODEs | Untreated steady state for every virtual patient (solved numerically), mass balance through ALA → PBG → heme (2:1 and 4:1 stoichiometry), units (hours, µmol, mg, L), and parameter provenance |
| Calibration | 31 targets from the givosiran label, ENVISION, phase 1, the heme arginate studies, liver transplant and gene therapy. `aip_validate()` writes them to `aip_calibration.csv`. |
| Shiny | All 19 outputs rendered in `shiny::testServer` across 4 treatment settings. The app was then launched and viewed in headless Chromium with no output errors. |
| Map | Every edge reviewed for direction, inhibition semantics and numbers against the ODE model, then re-rendered to SVG and 150 dpi PNG |
| References | `python3 scripts/validate_refs.py`: each PMID fetched from PubMed and compared with its cited title |

## 2. Defects found in v1

### Code

1. **The model did not parse.** `$PARAM @annotated` was used with `//` comments instead of the `: value : description` format: "improper annotation format".
2. **It did not compile.** `SOLVERTIME` was used in `$TABLE`, where it is not defined.
3. **Hemin dosing crashed.** `rate = -2` (modelled infusion duration) was used without a `D_HEM_C`.
4. **The Shiny app embedded its own, different copy of the model.** That copy failed to compile for the same `SOLVERTIME` reason. The app also loaded `shinydashboard` and `plotly`, which were never declared, so it could not start at all.

### ODEs (found after patching the code)

5. **The baseline was not a steady state.** Initial conditions were set from ad hoc formulas (`ALA0_H/PBGD_ACT`, `HEME0*PBGD_ACT`). Hepatic ALA fell from 5.0 to 1.83 and ALAS1 mRNA from 1.0 to 0.82 within 30 days with no treatment at all.
6. **PBGD deficiency had no saturation.** PBGD entered only as a linear first-order sink, `KD_PBG*PBGD_ACT*PBG_LIV`. So AIP gave plasma ALA 2.8× and PBG 7.6× normal, against urine ALA ~12× and PBG ~300× ULN in recurrent attackers (Agarwal 2021). Restoring PBGD to 95 % ("gene therapy") lowered ALA only from 3.0 to 2.3× normal.
7. **Givosiran PK mixed units and lost mass.**
   - The SC dose in mg was divided by body weight and multiplied by 1000, then added to a state treated as a concentration.
   - Plasma lost `KUP_LIV*GIV_C`, but the liver received a different Michaelis–Menten expression with a spurious molecular-weight conversion.
   - Liver elimination had a half-life of 6 months, so knockdown was only 26 % at day 27 and kept building for a year. The label reports an 84 % fall in ALA by day 14.
8. **Hemin was dosed in µg into a state treated as µg/L.** Hepatic hemin reached 31,745 nmol/g, and ALAS1 mRNA was driven to 0.1 % of normal.
9. **The attack counter never fired.** `ATK_DAY` integrates time with plasma ALA above 4.5× normal, which no scenario reached. The AAR proxy was 0 for placebo and for every treatment. The summary's "~74 % AAR reduction" and "73 % ALA normalisation" were hard-coded `cat()` strings.
10. **Some conversions were meaningless.** Urinary excretion was multiplied by a "1440 min factor" in a model whose time unit is days, and glucose was entered in g/h against an EC50 in "g/h equivalent".

### Mechanistic map

11. **Edge labels were invisible.** `splines=ortho` does not draw edge labels; Graphviz warns about this.
12. **Numbers and directions on the edges were wrong or not mapped to the model.**
    - PK labels were wrong: "ka ~0.5/d", "renal ~25 %", "hemin t½ ~2 h", "~90 % knockdown".
    - Substrates pointed at the ALAS1 protein rather than at the reaction.
    - Liver transplant pointed at ALAS1 mRNA, though it acts by supplying normal PBGD.
    - An unsupported "CKD → HCC" edge was drawn.
    - "Givosiran TDM" was shown as if it were clinical practice.
    - Nothing linked the map to the ODE states.

### References

13. **47 of 57 references failed** the PubMed title check (wrong PMID or none).
    - About 16 appear to be fabricated, for example a "Racie 2010 Mol Ther GalNAc-ASGPR model", a "Bonkovsky 1992 haem arginate PK in volunteers" and a second "Sardh 2019 Clin Pharmacol Ther" phase 1 paper.
    - 3 were off topic.
    - The rest were real papers cited with wrong PMIDs.

## 3. Changes made (v2)

- **Model rewritten in hours, 23 compartments.**
  - Givosiran: SC depot and 2 transits, parent and AS(N-1)3' metabolite in plasma (label CL/F, V/F and metabolite ratio), hepatic ASGPR uptake into an endosomal depot, slow loading into RISC, and an Emax increase in ALAS1 mRNA degradation.
  - Heme pathway: ALAS1 mRNA and protein, hepatic ALA and PBG, ALAD (2 ALA → 1 PBG), Michaelis–Menten PBGD with half-normal Vmax (4 PBG → 1 heme), regulatory heme with Hill repression of ALAS1, and HO-1 induced by heme.
  - Hemin: plasma PK from Tokola 1986.
  - Plasma ALA and PBG cleared by the kidney at 0.7 × GFR (Floderus 2006); urine expressed in mmol/mol creatinine.
  - Precipitant load, which induces ALAS1 and adds heme demand.
  - Neural ALA effect compartment and per-patient attack threshold.
  - Homocysteine, through CBS heme dependence (the givosiran safety signal), and eGFR.
- **`aip_init()`** solves each patient's untreated steady state; maximum drift over 200 days is 2e-16.
- **Virtual population** (`aip_vpop()`, `aip_trial()`): variability in body weight, PBGD activity, basal induction, attack threshold, trigger rate and amplitude, and givosiran EC50. Triggers arrive as a Poisson process and run through a 90-day run-in, so "baseline" reflects ongoing attacks. Attacks are counted as threshold crossings at least 48 h apart.
- **Scenarios:**
  - Natural history; givosiran 2.5 mg/kg and 1.25 mg/kg monthly and 5 mg/kg every 3 months; weekly hemin prophylaxis; liver transplant; AAV5-PBGD (+5 % PBGD); latent carrier.
  - Acute attack untreated or treated with hemin, glucose, or both.
  - `aip_validate()` writes `aip_calibration.csv`.
- **Shiny app rewritten.** It sources the model file and has 9 tabs: patient profile · PK · PD key markers · clinical endpoints · acute attack treatment · scenario comparison · biomarkers · virtual ENVISION · calibration. It uses only shiny, mrgsolve, dplyr, tidyr and ggplot2. `shiny::req` is namespaced because mrgsolve also exports `req`.
- **Map.**
  - `splines=true`, so labels are drawn.
  - 14 edge labels and targets corrected.
  - A 12th cluster maps the 20 ODE state groups to the mechanism nodes.
  - 164 nodes, 12 clusters, 212 edges; 11,405 × 6,647 px at 150 dpi.
- **References rebuilt:** 96 entries in 10 sections, 96/96 verified against PubMed, with calibration sources marked. Non-PubMed resources (the Givlaari label, EPNET, the NAPOS drug database) are listed unnumbered.

## 4. Calibration result

Full table in `aip_calibration.csv` (virtual population n = 300 per arm).

Matches:

- **Givosiran PK** (label, 2.5 mg/kg):
  - Cmax 329 ng/mL (label 321), Tmax 3.8 h (3; range 0.5–8), terminal half-life 6.3 h (6).
  - AUC0-24 3,708 ng·h/mL (4,130), metabolite/parent AUC 0.43 (0.45).
- **ENVISION, attacks** (Balwani 2020):
  - Mean AAR 12.1 on placebo vs 3.3 on givosiran (trial 12.5 vs 3.2), a 73 % reduction (74 %).
  - 48 % of givosiran patients attack-free (50 %).
- **ENVISION, biomarkers:**
  - Baseline urine ALA/PBG medians 17.8/50.1 mmol/mol Cr (trial means 17.5–20/47–50).
  - Placebo urine ALA 16.5 at month 3 (15.7) and 15.7 at month 6 (16.2).
  - Givosiran urine ALA 1.17 at month 3 (0.8) and 0.78 at month 6 (1.3).
- **Label PD:** ALA falls 84 % by day 14 (83.7 %) and PBG 81 % (75.1 %).
- **Phase 1 (Sardh 2019):**
  - A single 2.5 mg/kg dose lowers ALA by at most 89 % (91 %).
  - Monthly 2.5 mg/kg suppresses ALA more than 5 mg/kg every 3 months (0.96 vs 2.65 mmol/mol at the quarterly trough), as reported.
- **Heme arginate:**
  - After 4 daily infusions, PBG is 17 % and ALA 9 % of the pre-treatment value (Mustajoki 1993: 16 % and 12 %).
  - The hemin/no-treatment PBG ratio at day 4 is 0.11 (Herrick 1989: 0.17).
  - The PK half-life of 10.8 h and volume of 3.4 L are fixed from Tokola 1986.
- **Healthy and carrier urine levels:** a healthy person has urine ALA/PBG of 0.61/0.13 mmol/mol, below the ULN of 1.47/0.137. A latent carrier has normal ALA and mildly raised PBG (1.8).
- **Liver transplant:** urine PBG falls to 1.3 % of the pre-transplant value within 24 h (Soonawalla 2004: normalised within 24 h).

Misses and limitations:

- **The attack-rate distribution is too narrow.** Median AAR is 12.0 vs 2.0 (trial 10.7 vs 1.0), and only 9.7 % of placebo patients are attack-free (17 %). The means match, but the virtual placebo arm has too few patients with very few attacks.
- **Givosiran over-suppresses PBG.** Month-6 urine PBG is 1.3 vs 4.4 mmol/mol on givosiran, and 46.5 vs 35.1 on placebo. PBGD saturation makes PBG fall steeply once ALAS1 flux drops below PBGD capacity. Label month-3 reductions are slightly low (ALA 90 % vs 93.8 %, PBG 91 % vs 94.5 %).
- **The single-dose effect lasts too long:** ALA stays more than 20 % below baseline for 203 days, against roughly 150–180 days. That target is approximate, read from the phase 1 figures.
- **Hemin prophylaxis does not help.** Weekly 3 mg/kg gives an AAR of 13.3 vs 12.0, and only 28 % of patients have fewer attacks, against 67 % with less frequent pain in the Marsden 2015 audit. In the model, HO-1 induced by hemin outlasts the hemin, which has a half-life of 11 h, so regulatory heme rebounds below baseline between weekly doses. That is the mechanism Schmitt 2018 proposed for recurrent attacks under chronic hemin, but it conflicts with the audit. The weekly regimen and HO-1 parameters are unconstrained.
- **AAV5-PBGD at +5 % lowers PBG by 24 %,** where D'Avola 2016 saw no biochemical change. Because AIP PBGD runs close to saturation, small changes in Vmax have large effects on PBG overflow. Absolute PBG (38 mmol/mol) stays within the range seen in untreated patients.
- **The 1.25 mg/kg dose gives an AAR of 4.3 vs 2.6 at 2.5 mg/kg.** In the ENVISION open-label extension both doses kept attacks low; no trial compared them head to head.
- **Long-term decline is not modelled.** In the 24–36-month open-label extension, AAR kept falling (median 0.4, 86 % attack-free); the model has no slowly reversible neural sensitisation, so it holds the 6-month rate.
- **Homocysteine (×1.17 at month 6) and eGFR are not quantitatively calibrated.** The model gives a direction only. The creatinine rise under givosiran (median +0.07 mg/dL) is not modelled.
- **Precipitants are abstract.** Triggers are a stochastic induction signal. Attacks in the virtual trial are counted at onset and are not treated with hemin, so hemin days are not simulated.
- **Some parameters are assumptions.** Hepatic ALA synthesis flux J0 (25 µmol/h, about 45 mg heme per day), ALAS1 half-lives, PBG inhibition of ALAD throughput (KI_PBG) and the fraction of hemin reaching the regulatory pool (F_REG = 0.7) are calibrated or assumed, not measured. F_REG is a lumped regulatory-pool efficiency, not a mass fraction.
