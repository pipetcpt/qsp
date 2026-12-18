# Dry Eye Disease (DED) — Validation Report

| | |
|---|---|
| Model | `dry-eye-disease/` (abbr `ded`) |
| Validated | 2026-12-18 |
| Validator | Claude Code scheduled routine · `claude-opus-5-5` (Claude Opus 5.5) |
| Version before | v1.0 (22 ODE states, 9 scenarios, time in days; did not parse) |
| Version after | **v2.0** rebuild: 25 ODE states in hours, 12 named scenarios, deterministic virtual-population responder analysis |
| Verdict | **FAIL → PASS (one documented miss).** v1.0 did not parse in mrgsolve. Once patched, the untreated eye was not a steady state. v2.0 passes 51 of 52 calibration checks (19 used for fitting, 33 independent). The one independent check it misses is the cyclosporine symptom effect, explained in §3.3. All 66 PubMed references verify, 42/42 Shiny outputs render in three input states in `testServer`, and all 8 tabs render in headless Chromium with no output errors. |
| Environment | R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, ggplot2, dplyr, tidyr, Graphviz 2.43, Chromium via Playwright |
| Reproduce | `Rscript ded_calibration_checks.R` (≈5 s) · `Rscript ded_shiny_test.R` · `Rscript ded_mrgsolve_model.R` |

---

## 1. What was wrong with v1.0

**v1.0 did not parse.** Forty-one `@annotated` `$PARAM` lines (`EC50_LIF : 1.0` and others) had no description field, and mrgsolve stopped with `improper annotation format`. The Shiny app called `mread_cache("ded", project = ".")`, which looks for a `ded.cpp` file that does not exist, so the app could not start either.

**Patched, it was not a disease model.** The numbers below come from v1 with only the missing descriptions added and nothing else changed:

| Defect | Evidence (patched v1, untreated) |
|---|---|
| No steady state; the untreated eye collapses | Within 90 days Schirmer fell 9.1 → 0.20 mm (its floor), mucin 59.5 → 1.4×10⁻⁴, osmolarity rose 322 → 390 mOsm/L, IL-17 31 → 277, and OSDI reached 100. By one year mucin was 4×10⁻²² and nerve density had fallen 21.7 → 2.3. |
| Arbitrary units throughout | Every drug was dosed as 0.8–1.6 "au" into a single compartment, with no tear film, tissue, dose in µg or link to a published concentration. Varenicline had no systemic PK, so the label exposure (Cmax 0.34 ng/mL) could not be checked. |
| Calibration self-declared | The "calibration anchors" were comments (e.g. "Schirmer +≥10 mm responder ~15 % vs ~5 %"). Nothing computed them, and no code produced a responder rate. |
| Scenario helpers not runnable | `DED_simulate_scenarios()` lived only in comments, used `purrr` without loading it, and built scenario 9 with `seq()` on two event objects. |
| Map semantics | The figure showed 18 inhibitions (drug actions, lipid → evaporation, goblet-cell loss → mucin, reflex impairment → secretion) as ordinary activation arrows, some labelled "⊣". Nodes that were referenced in edges inside the risk-factor cluster before they were defined were drawn in that cluster. As a result, epithelial apoptosis, goblet cells, evaporation and aqueous production all sat under "Epidemiologic drivers". Omega-3 was drawn as an effective therapy, which the DREAM RCT refutes. |
| References | 33 entries written as `PMID: n` with no links, so `validate_refs.py` read **0/33** and never contacted PubMed. Checked by hand, 6 PMIDs pointed to the wrong paper. DREAM pointed to a protein-design paper and Fox's Sjögren review to a likelihood-ratio paper. The OTX-101 phase 3 entry named the wrong first author, the OPUS-3 comfort paper the wrong authors and journal, and the Lifelines cohort entry gave a wrong title. Four entries had no PMID. |

## 2. v2.0 design

| Layer | States | Content |
|---|---|---|
| Topical PK (hours) | `CSA_T/CSA_C`, `LIF_T/LIF_C`, `LE_T/LE_C`, `PFHO`, `DQS`, `LUB` | Drop mass (28 µL × concentration) enters the tear film and drains with a 1.4 min half-life. A small fraction is absorbed into a 0.2 g cornea + conjunctiva compartment. Drug effects are driven by tissue concentration in µg/g. CsA 0.05 % BID gives a tissue trough of 0.67 µg/g, above the 0.236 µg/g immunomodulatory level reported by Tang-Liu 2005. Every drop also delivers vehicle fluid (`LUB`), so vehicle arms have a real, transient lubricant effect. |
| Nasal/systemic PK | `VAR_N`, `VAR_P`, `NASV` | A varenicline 0.12 mg nasal dose gives Cmax 0.32 ng/mL and Tmax 2.35 h (Nau 2021: 0.34 ng/mL, 2.0 h). The reflex tear flow follows the nasal mucosal amount. `NASV` represents the mechanical stimulation that any nasal spray, including vehicle, produces. |
| Tear-film water balance | `OSM` | Inflow = 1.03 µL/min × lacrimal capacity × corneal-afferent neural drive, plus reflex, diquafosol and vehicle flow. Evaporation = 0.14 µL/min × (1 + 1.5 × lipid-layer loss) × (1 − PFHO block). Osmolarity rises with the evaporation/inflow ratio and saturates, giving 302 in health, 324 in mixed DED and 347 mOsm/L in Sjögren. |
| Vicious circle | `INN`, `DC`, `TH17`, `MMP9` | Hyperosmolar and desiccation stress drive innate cytokines, then APC maturation, then Th17 priming. MMP-9 is 8.4 ng/mL in health and 46 / 108 ng/mL in mixed DED / Sjögren. Lifitegrast blocks LFA-1-dependent T-cell activity, a fast effect. CsA blocks IL-2-dependent Th17 priming, a slow effect (Th17 t½ 15 d). Loteprednol blocks innate cytokine production. |
| Tissue remodelling | `GC`, `BAR`, `LG`, `MG`, `NERVE`, `SENS` | Goblet cells and barrier turn over in days to weeks, while the lacrimal gland (t½ 40 d), meibomian glands (120 d) and corneal nerves (90 d) remodel over months. Lacrimal infiltration follows the primed Th17 pool. That is why CsA raises Schirmer while lifitegrast barely does. |
| Read-outs | (captures) | TBUT, Schirmer I, tCFS (NEI 0–15), eye-dryness VAS, OSDI, tear MMP-9, IOP. |
| Safety / placebo | `IOP`, `PLAC` | Steroid IOP response, with a multiplier for high responders. A masked-trial expectation response acts on symptoms only, so signs never move without a mechanism. |

**Steady state.** `ded_init()` pre-equilibrates every patient with a 20-year drug-free run. Over one further untreated year the maximum relative drift of the 12 PD states is 7×10⁻¹⁰ across five phenotypes. The default `$INIT` is that state for the default parameters, with drift 7×10⁻⁵ from rounding to four decimals.

**Responder rates** (Schirmer gain ≥ 10 mm) use 7-node Gauss–Hermite quadrature over lacrimal reserve (logit-normal, ω 0.6). Measurement noise has SD 6.8 mm for a change between two Schirmer tests, chosen so that the Cequa vehicle arm gives ≈ 9 %. The whole calculation is deterministic.

## 3. Calibration — computed in R (`Rscript ded_calibration_checks.R`)

All 52 rows are in `ded_calibration_results.csv`. The main trial comparisons:

| Trial / source | Endpoint | Published | Model | Use |
|---|---|---|---|---|
| Tomlinson 2009 | flow, healthy / ADDE (µL/min) | 1.03 / 0.40 | 1.03 / 0.40 | fit / indep |
| Tomlinson 2009 | evaporation, healthy / EDE (µL/min) | 0.14 / 0.26 ± 0.16 | 0.14 / 0.30 | fit / indep |
| Lemp 2011 | osmolarity, normal / mild-mod / severe | 302 / 315 / 336 | 302 / 324 / 347 | fit / indep / indep |
| Chotikavanich 2009 | tear MMP-9, controls (ng/mL) | 8.39 | 8.4 | fit |
| GOBI (Tauber 2023) | tCFS TE wk 8 / wk 2 | −0.97 / −0.6 | −1.19 / −0.85 | fit / indep |
| GOBI | VAS dryness TE wk 8 / wk 2 | −7.6 / −4.7 | −4.4 / −2.7 | fit / indep |
| MOJAVE (Sheppard 2023) | tCFS change, PFHO / saline | −2.3 / −1.1 | −1.9 / −0.7 | indep / fit |
| MOJAVE | VAS dryness change, PFHO / saline | −29.4 / −19.2 | −26.4 / −22.0 | indep / fit |
| OPUS-2 / OPUS-3 | eye-dryness TE d84 | 12.61 / 7.16 | 6.7 | fit |
| OPUS-3 | eye-dryness TE d14 | 7.85 | 6.6 | indep |
| OPUS-2 | corneal staining TE d84 | none | −0.45 (NEI 0-15) | indep |
| Cequa (Goldberg 2019) | ≥ 10 mm Schirmer, vehicle / CsA 0.09 % | 9.2 % / 16.6 % | 7.4 % / 14.9 % | fit |
| Cequa | corneal staining TE | significant | −1.2 | indep |
| Cequa | symptom TE d84 | **no separation** | **+10.0 VAS** | indep — **miss** |
| Sall 2000 | CsA 0.1 % vs 0.05 % responders | no dose-response | +0.05 pts | indep |
| Kunert 2002 | goblet cells after 6 mo CsA | increase | ×1.11 | indep |
| ONSET-2 (Wirta 2022) | ≥ 10 mm Schirmer, vehicle / varenicline | 27.8 % / 47.3–49.2 % | 27.3 % / 45.5 % | fit |
| Takamura 2012 | diquafosol − hyaluronate tCFS, wk 4 | −0.03 | −0.46 | indep |
| Korenfeld 2021 | loteprednol 2 wk IOP | events 0.6 % vs 0.2 % | +0.37 mmHg (high responder +2.2) | indep |
| DREAM 2018 | placebo OSDI change at 12 mo / signs | −12.5 / none | −12.3 / 0.0 | fit / indep |

### 3.1 What the model explains

* **Why vehicle arms improve.** Each drop carries vehicle fluid that lubricates and, for hypotonic saline, dilutes the tear film for about 20 minutes. Patients in masked trials also have an expectation response on symptoms. Together these give MOJAVE saline −0.7 tCFS and −22 VAS without any pharmacology, and a −12 OSDI placebo response in DREAM with no change in signs.
* **Why CsA is slow and lifitegrast fast.** CsA acts on Th17 priming, so its effect waits for the effector pool to turn over (t½ 15 d) and the lacrimal gland to recover (t½ 40 d). Only 26 % of the 6-month Schirmer gain is present at 4 weeks. Lifitegrast acts on the activity of T cells already in the conjunctiva. Its day-14 symptom effect (6.6) is already its day-84 effect, matching OPUS-3's 7.85 → 7.16.
* **No dose-response for CsA 0.05 → 0.1 %.** Tissue levels at 0.05 % already give 74 % occupancy, so doubling the dose changes responders by less than 0.1 point. This reproduces Sall 2000.
* **ONSET-2's high vehicle response** comes from mechanical stimulation of the nose by the spray itself (`FREF_VEH`), because Schirmer was measured minutes after the in-office spray. Varenicline adds a pharmacological reflex on top.

### 3.2 Where the fit is loose

* PFHO symptom effects sit at the low end of the published CIs (wk 8 −4.4 vs −7.6, CI to −3.4), and the OPUS effect (6.7) matches OPUS-3 better than OPUS-2. The symptom read-out is a single saturating map from one "drive", and it cannot match every instrument at once.
* Diquafosol beats hyaluronate on tCFS by 0.46 points, near the edge of the ±0.5 non-inferiority band (published −0.03).

### 3.3 The miss: cyclosporine and symptoms

In the model, CsA 0.09 % improves eye-dryness by 10 VAS points more than vehicle at day 84. Goldberg 2019 found that the global symptom score fell about 30 % in **both** arms, with no separation. The miss is structural. CsA raises Schirmer by restoring the lacrimal gland, and in a water-balance model more tear flow lowers osmolarity and break-up, which lowers symptoms. Two attempts to separate the effects made things worse: lowering CsA potency while raising lacrimal sensitivity, and the reverse. In both, the extra flow carried the symptom benefit with it, and the loop gain became unstable (`A_LG` = 3 gave drift). Sall 2000 did report subjective CsA benefits (blurred vision, use of artificial tears), so the trials disagree. The model's CsA symptom prediction should still be read as an upper bound.

## 4. Shiny app

The app was rewritten to `source("ded_mrgsolve_model.R")`, so it runs the validated model and contains no second copy. It has 8 tabs: patient profile and water balance, PK (tissue levels, occupancy, varenicline plasma), PD inflammation panel, clinical endpoints, scenario comparison (12 scenarios), biomarkers (MMP-9 against the 40 ng/mL cut-off, osmolarity against 308/315, IOP), virtual trials (the calibration table) and about.

* `Rscript ded_shiny_test.R`: **42/42** outputs render in three input states (default, Sjögren + LASIK + loteprednol→CsA over 182 d, healthy + varenicline).
* Headless Chromium: all 8 tabs render plots and tables with no `shiny-output-error`. The only console message is a 404 for the favicon.
* Fixed during testing: mrgsolve exports its own `req()`, which masked `shiny::req` and broke the scenario tab. The app now calls `shiny::req` explicitly. The daily-mean helper also used to report the lone sample that opens an unfinished last day, which drew a spurious hook at the end of every curve. That sample is now dropped.

## 5. References

The file was rebuilt with **66 entries**, every one a PubMed link. `python3 scripts/validate_refs.py dry-eye-disease/ded_references.md` reports **66/66 verified**. The 6 wrong PMIDs were replaced with the correct ones: DREAM 29652551, Fox 2005 16039337, Goldberg 2019 30965064, Nichols 2018 29440868, and Lifelines 32376389 with its correct title. The four entries without a PMID now have one: Luo 2004 15557435, GOBI 36574848, ONSET-1 36107843, Matsumoto 2012 22739038. Calibration sources were added: Tomlinson 2009, Mathers 1993, Gaffney 2010, Lemp 2011, Sullivan 2010, Chotikavanich 2009, Kunert 2002, Tang-Liu 2005, Nau 2021, Takamura 2012, Korenfeld 2021, MOJAVE, OPUS-1 and Schiffman 2000. Entries marked **[cal]** state the number used.

## 6. Mechanistic map

The map was kept at 109 nodes in 11 clusters, with these corrections:

* 18 inhibitory edges now use `arrowhead=tee`: green for drug actions, red for pathological inhibition.
* All edges were moved to the top level, so each node is drawn in the cluster that defines it.
* Added to match v2: the tear-film → tissue PK steps for CsA and lifitegrast, varenicline plasma, the nasal-spray vehicle, the drop vehicle / hyaluronate lubricant, steroid IOP, and the v2 links Th17 → lacrimal infiltrate (`A_LG`), inflammation → gland dropout (`A_MG`) and inflammation → nerve loss (`A_N`).
* Lifitegrast → DC maturation and CsA → DC maturation were removed (not mechanisms in v2). CsA → "lacrimal-gland CsA concentration" was relabelled, because topical CsA acts at the ocular surface.
* Omega-3 is now grey and dotted, "no benefit vs placebo (DREAM 2018)".

The map was re-rendered to SVG and 150 dpi PNG.

## 7. Limitations (kept in the model README)

* Representative-patient trial arms. Only Schirmer responder rates use a virtual population; continuous endpoints come from one phenotype per trial.
* Regression to the mean is folded into the vehicle-lubricant and expectation parameters rather than modelled explicitly.
* Tissue PK fractions (`FA_*`), tissue half-lives and EC50s other than CsA's are assumptions. They are constrained only through trial effect sizes.
* Symptoms come from one saturating map of a single drive, so instrument differences (OSDI, VAS, global symptom score, SANDE) are not represented.
* Not modelled: punctal plugs, autologous serum, thermal pulsation/IPL, omega-3 (null in DREAM), contact lenses, and environmental exposures beyond a single humidity multiplier.
