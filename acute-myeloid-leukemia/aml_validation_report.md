# Acute Myeloid Leukemia QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and executed), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (2026-06-23, labelled "2.0" in its header) → **v2.0** (this validation) |
| Verdict | **v1: fail.** It did not compile, and once patched it had no steady state and no valid time units; its Shiny app contained no model. **v2 passes** the checks below; 55 of 62 calibration targets fall within range, and §4 lists the 7 misses. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was run as shipped and then with each blocking error patched in turn; each defect was confirmed with a diagnostic script. v2 runs end to end (`Rscript aml_mrgsolve_model.R`, ~4 min) and writes `aml_calibration.csv`. |
| ODEs | Steady state of the healthy host over 365 days (drift exactly 0). Unit consistency: days; mg, L, mg/L; µM for ara-C and ara-CTP; ×10⁹/L; marrow units. Every non-measured parameter is marked `ASSUMED`. |
| Calibration | 62 targets: product-label PK, Marcucci 2005, Agarwal 2017, Plunkett 1987, Muindi 1992, Löwenberg 2009, Fernandez 2009 (E1900), VIALE-A, VIALE-C, Konopleva 2016, ADMIRAL, Stein 2017, APL0406 and Warrell 1991. Virtual populations of 300 patients per arm. |
| Shiny | All 17 outputs rendered in `shiny::testServer` for six regimens. The app was launched and all 9 tabs, including a virtual trial, were viewed in headless Chromium: no `shiny-output-error` and no page errors. |
| Map | Every edge was reviewed for direction and inhibition semantics and for agreement with the ODE model, then the map was re-rendered to SVG and a 150-dpi PNG. |
| References | v1 used a `[Tag] Authors "Title"` layout that `validate_refs.py` cannot parse (0/0 checked), so its 50 PMIDs were checked directly against PubMed. v2: `python3 scripts/validate_refs.py acute-myeloid-leukemia/aml_references.md` → 60/60. |

## 2. Defects found in v1

### Code
1. **It did not run.** `library(patchwork)` failed. With that removed, `mcode()` failed because 9 compartments (`ANC_circ`, `LSC`, `MRD_log`, …) were listed in `$CAPTURE`.
2. With both patched, scenario 3 crashed (`param(mod, param(...))` was applied to a parameter object). Scenarios 4 and 7 used the same pattern.
3. Initial conditions were assigned in `$MAIN` (`LSC_0 = 500`), so every later `init()` override was silently ignored. The "R/R" and "APL" patients started from the same state as everyone else.
4. **The Shiny app contained no ODE model.** `simulate_aml()` was a hand-written loop with hard-coded response probabilities (`cr_prob = 0.66` for VEN+AZA, `0.95` for ATRA+ATO, …), so the dashboard displayed numbers typed into it, not simulated ones.

### ODEs and units
5. **Mixed time units.** PK constants were per hour (venetoclax CL 15.6 L/h, ka 0.54/h) while doses were placed on a time axis in days, so every drug was eliminated 24× too slowly. A single venetoclax dose peaked at day 2.5.
6. **No steady state and unbounded growth.** The leukaemic stem-cell net rate was a constant +0.08/day, and the carrying capacity `K_LSC_carry` was declared but never used. With no drug, the leukaemic progenitors reached 2.8×10¹⁷ (×10⁶ cells) by day 180.
7. **Blood counts were independent of the leukaemia and drifted upward.** The Friberg chain had a zero-order production term whose fixed point was not the baseline: untreated, ANC went from 3.5 to 7.0 and platelets from 200 to 324 while marrow blasts reached 100 %.
8. **Chemotherapy did not work and did not cause myelosuppression.** Under 7+3, blasts rose to 83 % by day 28 and the ANC never fell below 3.5. Idarubicin was dosed into the cytarabine compartment.
9. **Enasidenib was not modelled.** Its scenario reused the azacitidine compartment with enasidenib-like numbers. ATRA and arsenic were bolused into central compartments with hard-coded volumes. `MRD_log` was the log of an absolute cell count in ×10⁶ units, compared with a threshold of −4.5 (0.03 cells), and `tumor_vol` duplicated the sum of the states.

### Map
10. Wrong or reversed edges:
    - `Cytarabine → Topoisomerase II`: cytarabine acts through ara-CTP and DNA polymerase.
    - `FLT3_receptor → FLT3_ITD`: the mutation activates the receptor, not the reverse.
    - `BIM → BCL2` drawn as activation.
    - `DNA methylation → PUMA` drawn as "reactivation of TSGs": methylation silences them.
    - `2-HG → EZH2 activation`: 2-HG inhibits KDM demethylases.
    - ATRA and arsenic "degrading PML-RARα" drawn as activating arrows.
    - `PML-RARA → RARα` drawn as activation.
    - Endpoint cascade `CR → MLFS → MRD`.
    - `BM blasts → CR`.

    There was no link to the ODE model.

### References
11. **36 of 50 PMIDs pointed to unrelated papers** (for example, VIALE-A was cited as "An uncommon overlap of two common rheumatological disorders", Friberg 2002 as a lung-cancer chemotherapy trial, and Ward 2010 as "How cats lap"). One further correct entry (Pitt 2015) concerned T-ALL, and Perl 2019 was listed twice.

## 3. Changes made (v2)

- **Model rewritten: 35 ODE states, time in days.** The PK is written in published per-hour constants and converted in `$MAIN`. Initial conditions are in `$INIT`, so `init()` and `idata` `_0` columns work.
- **Niche competition.** Normal cells and two leukaemic clones share the signal `s = 1/(1+ks·X)`, with `ks = 2aN − 1`, so the healthy marrow is an exact steady state. A clone with higher self-renewal displaces normal haematopoiesis, which, together with cytokine suppression of normal output, produces the ANC 0.8, platelets 55 and Hb 9.4 seen at 60 % blasts.
- **Clonal structure.** A drug-sensitive clone and a resistant subclone (lower chemo, venetoclax and HMA sensitivity, optionally FLT3-negative) each have stem/progenitor and blast pools. An extinction factor stops regrowth from below about one cell.
- **Pharmacology.**
  - Ara-CTP forms by saturable formation and is eliminated with a 3.5-h half-life.
  - Daunorubicin is a 2-compartment model.
  - Azacitidine depletes a DNMT1-activity state.
  - Venetoclax is a 2-compartment model with a posaconazole CYP3A switch.
  - Gilteritinib is a 2-compartment model driving FLT3 inhibition.
  - Enasidenib suppresses a plasma 2-HG state.
  - ATRA has CYP26 auto-induction.
  - Arsenic trioxide is a 1-compartment model.
  - Cytotoxic drugs kill cells; differentiating agents lower self-renewal and force maturation into circulating leukaemia-derived cells, which feed the differentiation-syndrome flag.
- **Response definitions** follow ELN: CR, CRh and CR+CRi (marrow blasts < 5 %), and flow MRD < 0.1 %. They are read at the trial-appropriate assessment days. 7+3 for E1900 includes re-induction when day-14 blasts are ≥ 5 %.
- **Virtual populations** (`aml_vpop()`): per-patient chemo, BCL-2 and differentiation sensitivities, subclone prevalence and size, self-renewal and marrow reserve. Five presets: fit young, fit older, unfit, R/R and APL.
- **17 regimens:**
  - natural history;
  - 7+3 with daunorubicin 45 or 90 (Löwenberg and E1900 schedules);
  - azacitidine, and venetoclax + azacitidine;
  - LDAC, and venetoclax + LDAC;
  - venetoclax monotherapy;
  - venetoclax 70 mg + posaconazole, and the dosing error of 400 mg + posaconazole;
  - gilteritinib, and HiDAC salvage;
  - enasidenib;
  - ATRA + arsenic trioxide, and ATRA monotherapy.
- **Shiny app rewritten.** It has 9 tabs (patient profile, PK, burden and MRD, haematologic toxicity, clinical endpoints, scenario comparison, biomarkers, virtual population, calibration), sources the model file, and uses only shiny, mrgsolve, ggplot2, dplyr and tidyr.
- **Map.** The 10 wrong edges were corrected. Twenty nodes were added: cytarabine activation (dCK, ara-CTP, cytidine deaminase), posaconazole–CYP3A4, CYP26, OXPHOS, the differentiation block, marrow failure, and an ODE-state cluster mapping the map onto the model. The map now has 179 nodes, 12 clusters and 261 edges (`newrank=true` is required to avoid a Graphviz `init_rank` crash).
- **References rebuilt.** There are 60 entries in 9 sections, all verified against PubMed. Calibration sources added include Löwenberg 2009, Fernandez 2009, VIALE-C, Konopleva 2016, Marcucci 2005, Agarwal 2017, Plunkett 1987, Muindi 1992, Warrell 1991, Stiehl 2014/2015/2020 and Heuser 2021.

## 4. Calibration result (`aml_calibration.csv`, 55/62 within range)

**Matches**

- **Self-consistency:** zero drift of the healthy host over a year.
- **PK:**
  - Venetoclax Cmax 1.68 µg/mL, AUC24 32.6 µg·h/mL, Tmax 6.5 h.
  - Posaconazole Cmax ×7.1 and AUC ×8.4 (×7.1 and ×8.8 reported); 70 mg with posaconazole gives 1.5× the exposure of 400 mg alone.
  - Azacitidine Cmax 561 ng/mL at 0.55 h, IV half-life 0.36 h.
  - Ara-C 0.18 µM at steady state on CI and 44 µM at the end of a HiDAC infusion, with ara-CTP saturating (×8.8 rather than ×240).
  - Daunorubicin terminal half-life 24 h.
  - Gilteritinib Cmax 361 ng/mL, AUC 7,640 ng·h/mL, half-life 130 h, trough FLT3 inhibition 92 %.
  - Enasidenib Cmax 12.8 µg/mL, AUC 298 µg·h/mL.
  - ATRA day-1 Cmax 344 ng/mL, with AUC falling to 0.37× by day 28.
- **Presentation and natural history:** ANC, platelets and Hb at diagnosis are within the reported ranges. Untreated, marrow blasts reach 98 % and ANC 0.05 after 8 weeks.
- **7+3:** ANC nadir 0.05; ANC ≥ 0.5 on day 24.5; CR documented around days 35–37.
  - Löwenberg cycle-1 CR 42 / 55 % (35 / 52 % reported).
  - E1900 CR 63 / 66 % (57.3 / 70.6 %).
- **VIALE-A:** CR 15.7 / 37.0 % (17.9 / 36.7 %); CR+CRi 23.3 / 60.7 % (28.3 / 66.4 %); first response at 1.8 months (1.3).
- **VIALE-C:** 12.3 / 41.7 % (13 / 48 %).
- **Posaconazole with the label dose cut:** 65 % CR+CRi, the same efficacy as venetoclax 400 mg alone.
- **Venetoclax monotherapy, R/R:** 18.7 % (19 %).
- **ADMIRAL:** gilteritinib CR/CRh 35 % (34 %) and CR 26 % (21 %); HiDAC-type salvage 10 % (15 %). Gilteritinib in FLT3-wild-type disease: 0 %.
- **Enasidenib:** CR 21.3 % (19.3 %), median time to CR 2.8 months (3.7), differentiation-syndrome flag 11 % (7 % grade 3–4; about 12 % any grade).
- **APL0406:** CR 100 %, median time to CR 28 days, differentiation-syndrome flag 20 % (19 %).

**Misses and limitations**

- **Depth of remission after 7+3 is under-predicted.** Only 16 % of CRs are flow-MRD-negative, against about 60–70 %. Leukaemic regrowth between day 7 and count recovery (about 0.07/day) erodes the nadir, and because log-kill is proportional to the sensitivity multiplier, the CR and MRD thresholds cannot be separated by retuning the kill constants. This needs a slower post-chemotherapy regrowth phase (for example a quiescent LSC pool).
- **Enasidenib ORR 29 % vs 40.3 %.** The model has no partial-remission category; its CR rate is on target.
- **ATRA monotherapy CR 37 % vs about 85 %, and no relapse by day 240 on ATRA alone.** The APL population has no resistant subclone, so the auto-induction (AUC down 63 %) reduces efficacy but does not produce the observed relapses. Molecular remission after ATRA + ATO is 91 % (100 %).
- **Platelet recovery after 7+3 is on day 34.8** (target ≤ 34). The azacitidine SC apparent half-life is 0.43 h vs 0.69 h; matching it would push Tmax beyond 0.5 h.
- **Not modelled:** survival and early death, consolidation and transplant, infection and bleeding, CRS from immunotherapies, tumour lysis, and secondary/therapy-related AML biology. Gemtuzumab, midostaurin, quizartinib, ivosidenib and CPX-351 appear in the map only.
- **ASSUMED parameters:** all kill and self-renewal-reduction constants, synergy factors, niche and suppression constants, and the population distributions are tuned to the trial endpoints above, not measured. A typical "fit" patient has a chemo-sensitivity multiplier of about 0.2, because the multipliers scale population-level constants.
