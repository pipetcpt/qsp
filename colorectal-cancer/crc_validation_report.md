# Validation report: Colorectal cancer QSP model

**Date (UTC):** 2026-12-16
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Position in queue:** alphabetical #108 (`colorectal-cancer/`)
**Environment:** R 4.3.3, mrgsolve 2.0.1, shiny, Graphviz 2.43, headless Chromium (Playwright)
**Verdict:** **FAIL → PASS (v2).** v1 was discarded and rebuilt as a 32-state model in real units (days, mg, mg/L). 58/66 automated checks pass. The 8 misses are recorded below.

---

## 1. What was checked

| Area | Method | Result |
|---|---|---|
| References | `python3 scripts/validate_refs.py crc_references.md` | **v1: 0/40 verified.** No entry had a PMID; all were search links. Two (a "QSP model for colorectal cancer coupling tumor growth with immune dynamics" and a "mechanistic modelling framework integrating tumour heterogeneity") could not be found in PubMed. **v2: 56/56 verified** in 9 sections, plus 7 product labels. Citation text is generated from the PubMed record, and every calibration source carries a "Calibration use" line. The validator script also misread titles that start with comma-separated drug names (such as "Encorafenib, Binimetinib, and ...") as author lists; this was fixed in `scripts/validate_refs.py`, and re-checking `cad_references.md` still gives 53/53. |
| ODEs | units, invariants, mass balance | v1 had none (§2). In v2, the untreated clone ratios, ANC and CD8 pool are exact invariants (drift 2e-16 over 1 year). CEA tracks the viable burden within 2.3 % (quasi-steady). For platinum, CL·AUC/dose = 0.996. |
| Code | `Rscript crc_validation.R` | v1 did not compile (§2). v2 runs 12 typical-patient scenarios plus 15 virtual-population arms (n = 400 each) in about 2 min on 4 cores. |
| Calibration | 66 checks against 9 trials and 7 labels | §4 |
| Shiny | `crc_shiny_test.R` (24 outputs × 5 input sets in `testServer`), then all 9 tabs in headless Chromium | v1's app sourced a model that did not compile, so it had never rendered. v2: **120/120 outputs**, 9/9 tabs, 0 output errors, 0 page errors. |
| Map | direction, inhibition semantics, consistency with the ODEs | v1 had 172 nodes and 12 clusters but **0 inhibitory arrowheads**. Red colour was used for both activation ("Phosphorylates", "Transcription") and inhibition, and several edges pointed the wrong way: OS→PFS, NK→cetuximab, 5-FU→DPD, and the ERK and SMAD feedbacks drawn as direct inhibition by ERK/SMAD4. v2 has 191 nodes, 13 clusters and 47 tee edges, with those directions corrected. The labels now match v2: bevacizumab is linear (not TMDD), the pembrolizumab KD is 29 pM (not 0.4 nM), and the 5-FU 46-h infusion is shown. A new cluster maps the v2 ODE states. Re-rendered as SVG and 150 dpi PNG (`newrank=true`). |

## 2. Defects found in v1

A. **Did not compile.** Every compartment was declared in both `$CMT` and `$INIT`. Five compartments were also listed in `$CAPTURE`. The no-treatment run used an empty event object (mrgsolve error), and the 5-FU bolus used `rate = -2` without a duration.

B. **No disease time scale.** With A patched, tumour growth was set in h⁻¹: kg = 0.008 h⁻¹ gives a volume doubling time of 3.6 days. An untreated 35 mm lesion reached 87 mm in 29 days, and the natural-history "PFS" was 6 days. Real mCRC volume doubling time is months.

C. **Numerical failure and inert drugs.** FOLFOX produced NaN from day 9 onwards. FOLFIRI, FOLFIRI + bevacizumab and FOLFIRI + cetuximab left the tumour unchanged (best response 0 %, CEA flat at 10 ng/mL). Pembrolizumab in MSI-H disease progressed at day 8. The kill term summed up to six Emax effects into a rate that was then capped at 0.99 h⁻¹.

D. **Units.** The Pt-DNA adduct was driven by plasma mg/L with no dose conversion. Cetuximab and pembrolizumab occupancy used nM against KD values that saturated at any dose. The bevacizumab "TMDD" mixed mg/L·nM⁻¹ terms with an amount compartment. Regorafenib was a constant 2 µg/mL switch.

E. **Calibration table never tested.** The README claimed calibration to MOSAIC, CRYSTAL, NO16966, TRIBE and KEYNOTE-177. No output had ever been compared with them, and MOSAIC is an adjuvant trial with no tumour-response endpoint.

## 3. v2 structure (time in days)

- **PK.**
  - 5-FU: Michaelis–Menten. V 35 L, Vmax 3100 mg/h, Km 15 mg/L. Infusion AUC 20.7 mg·h/L; bolus t½ 11 min.
  - Oxaliplatin: 2-compartment, as ultrafilterable Pt. CL 15 L/h. V1, Q and V2 were fitted to the label Cmax and AUC0-48.
  - Irinotecan: 2-compartment. CL 13.3 L/h/m²; V and Q were fitted to the label Cmax and a 10 h t½. 15 % of irinotecan clearance forms SN-38, which is fitted to the label Cmax and AUC. UGT1A1\*28/\*28 cuts the glucuronidated 75 % of SN-38 clearance to 35 %.
  - Bevacizumab: 2-compartment (label CL 0.23 L/d). VEGF-A is bound at quasi-equilibrium (KD 1.1 nM).
  - Cetuximab: 1-compartment with linear plus saturable clearance, fitted to the label peak and trough.
  - Pembrolizumab: 2-compartment (Ahamadi 2017).
  - Regorafenib: oral 1-compartment, with CL/F and V/F taken from the label AUC and t½.
- **Effect compartments.**
  - TS inhibition: ke0 0.5/d.
  - Pt-DNA adducts: repair t½ 7 d.
  - SN-38/Top1: ke0 0.5/d.
- **Tumour clones.**
  - S: chemo-sensitive.
  - R: chemo-resistant (8 % relative chemo kill). Pre-existing at median 1 %, plus drug-induced conversion μ = 0.14 per unit chemo kill.
  - X: RAS/EGFR-ECD-mutant subclone (2.5 % of RAS-WT tumours). EGFR-independent and chemo-resistant.
  - I: immune-escape clone.

  Net growth is G0 = 0.0102/d (VDT 72 d; prior from Claret 2009), with a logistic cap. Bevacizumab and regorafenib reduce growth. Cetuximab reduces growth (15 % EGFR-dependent share) and kills (ADCC/apoptosis) in RAS-WT S and R cells only. Killed cells pass through two transit stages before they leave the lesion.
- **Immune.** The CD8 pool expands up to 7-fold × antigenicity (MSI-H 1, MSS 0.03) × PD-1 occupancy. Extra kill is KI·(TE·(1 − SUP·(1 − occ)) − (1 − SUP)), so the untreated state is unchanged.
- **Markers.**
  - Total VEGF-A rises about 24-fold on bevacizumab because complexes clear slowly.
  - CEA: t½ 3 d, produced by viable cells.
  - ctDNA: t½ 114 min. Shed by viable cells and released from cleared cells.
- **Toxicity.** Friberg neutropenia chain: MTT 5.2 d, γ 0.17, linear drug slopes for 5-FU, Pt and SN-38. Oxaliplatin neuropathy index in mg/m²-equivalents, with recovery t½ 180 d. The patient-level grade-3 threshold has median 1300 and ω 0.5.
- **Virtual population.** Between-patient variability in G0, chemosensitivity, resistant fraction, SLD0, ANC0, myelotoxicity, 5-FU Vmax, immune kill, EGFR dependence, the immune-escape fraction and the neuropathy threshold. Refractory patients grow faster (G0 0.0154/d). Their death hazard is h0·burden², fitted to CORRECT.
- **Endpoints.** RECIST 1.1 on 8-weekly scans. PR/CR must be confirmed at the next scan. PD is +20 % and +5 mm over nadir. Kaplan–Meier medians interpolate between event times.

## 4. Calibration and validation results (`crc_validation_output.txt`)

| Target | Source | Model | |
|---|---|---|---|
| 5-FU infusion AUC · bolus t½ | Kaldate 2012 ~20 · label ~16 min | 20.7 · 11 min | PASS |
| Pt Cmax · AUC0-48 | label 0.814 · 4.25 | 0.805 · 4.25 | PASS |
| Irinotecan Cmax · SN-38 Cmax · AUC | label 1.66 · 26.3 · 229 | 1.66 · 26.4 · 229 | PASS |
| SN-38 AUC ratio for \*28/\*28 | ~2-fold | 1.95 | PASS |
| Bevacizumab t½ · trough | ~20 d | 21.2 d · 74 µg/mL | PASS |
| Cetuximab peak · trough at steady state | label 168–235 · 41–85 | 200 · 60 | PASS |
| Pembrolizumab accumulation · trough | label 2.1 | 2.3 · 30 µg/mL | PASS |
| Regorafenib Cmax · AUC | label 3.9 · 70.4 | 3.5 · 70.2 | PASS |
| LV5FU2 ORR · PFS · grade 3-4 neutropenia | de Gramont 2000: 22.3 % · 6.2 mo · 5.3 % | 22.3 % · 7.1 · 4 % | PASS |
| FOLFOX ORR · PFS · neutropenia | 50.7–54 % · 8.0–9.0 mo · 42–44 % | 54 % · 8.6 · 35 % | PASS |
| FOLFIRI ORR · PFS · neutropenia | Tournigand 2004: 56 % · 8.5 · 24 % | 52 % · 8.2 · 21 % | PASS |
| + bevacizumab: PFS ratio · ΔORR | NO16966: 1.18 · −2 pp | 1.18 · +7 pp | PASS |
| + cetuximab, RAS-WT: ORR · ΔORR · PFS ratio | CRYSTAL: 66.3 % · +27.7 · 1.36 | 70.8 % · +19 · 1.49 | PASS |
| + cetuximab, RAS-mutant: PFS ratio | no benefit | 1.00 | PASS |
| Pembrolizumab, MSI-H: ORR · PD · PFS24 | KEYNOTE-177: 43.8 · 29.4 · 48.3 % | 51.5 · 24.5 · 46.5 % | PASS |
| Chemotherapy, MSI-H: ORR · PFS | 33.1 % · 8.2 mo | 28 % · 7.1 | PASS |
| CORRECT: DCR · PFS · OS, regorafenib vs placebo | 41/15 % · 1.9/1.7 · 6.4/5.0 | 39.5/16 · 1.83/1.81 · 6.0/4.8 | PASS |
| Grade 3 neuropathy: FOLFOX to progression · 12 adjuvant cycles | 34 % · MOSAIC 12.4 % | 36.5 % · 13.5 % | PASS |
| CEA in responders at week 8 · ctDNA at day 14, responders vs non-responders | falls · deeper fall | 0.25 × baseline · −0.11 | PASS |
| **FOLFOX PFS at 24 months** | ~10 % | **29 %** | **MISS** |
| **FOLFIRI ORR vs CRYSTAL control** | 38.6 % | **52 %** | **MISS (cross-trial)** |
| **FOLFIRI+BEV/FOLFIRI PFS ratio** | Hurwitz IFL 1.71 | **1.14** | **MISS (backbone)** |
| **Cetuximab monotherapy, refractory: ORR · PFS · OS** | Karapetis 2008: 12.8 % · 3.7 · 9.5 | **2.5 % · 1.8 · 6.4** | **MISS ×3** |
| **Pembrolizumab CR** | 11.1 % | **32 %** | **MISS** |
| **PD as best response on chemotherapy, MSI-H** | 12.3 % | **1.3 %** | **MISS** |

## 5. Recorded misses, deviations and limitations

1. **Long PFS tail on chemotherapy.** Slow-growing patients with few resistant cells stay controlled on continuous FOLFOX for 2 years. The model then gives 29 % PFS at 24 months, against roughly 10 %. Treatment breaks, cumulative toxicity, dose delays and new non-target lesions are not modelled; all of them shorten real PFS.
2. **Primary chemoresistance is under-represented.** Only 1 % of patients have PD at the first scan, against about 12 % observed. Raising the resistant-fraction spread (ω up to 2.2) did not change this. Progression at 8 weeks needs net growth under therapy, which requires a non-responding phenotype that the current variability structure does not produce.
3. **Cetuximab monotherapy versus combination.** A single EGFR effect (growth share 15 %, kill 0.002/d with a patient multiplier) reproduces CRYSTAL. It is too weak for the fast-growing refractory population in CO.17. Making it strong enough for CO.17 makes FOLFIRI + cetuximab control almost every RAS-WT tumour for 2 years.
4. **Pembrolizumab CR.** Deterministic immune kill that exceeds growth eventually eradicates the lesion, so CR is 32 %, not 11 %. An immune-escape clone (I) was added. Making it common enough to cap CR at 11 % lowered 24-month PFS to about 25 %, against an observed 48 %. Its median was set at 1e-7 to keep PFS24 correct.
5. **Cross-trial targets.** FOLFIRI is calibrated to Tournigand (ORR 56 %), not to the CRYSTAL control (38.6 %). The bevacizumab effect is fitted to NO16966; the larger Hurwitz increment used bolus IFL and is not reproduced.
6. **Assumptions.** The 5-FU Km, all effect-compartment rates, the total-VEGF complex clearance (sets the ~24-fold rise), the CEA t½, the immune parameters and all vpop ω are assumptions or fits. Leucovorin, dose delays and reductions, FOLFOXIRI, panitumumab, trifluridine/tipiracil and BRAF-targeted therapy are not simulated. OS is modelled only in the refractory setting, with no subsequent lines of therapy.

---

## 5b. Second independent validation on the same day (merged)

A second session validated this model on 2026-12-16 without seeing this one (commit `2d95d82`). It is recorded here because the two agreed on every conclusion about v1, which is the strongest evidence this log can give that those findings were real, and because three of its results were merged into this version.

**Where the two sessions agreed, independently.** Both found that v1 had never been run (all 20 compartments declared in both `$CMT` and `$INIT`, five of them also in `$CAPTURE`); that scenario 1 crashed on an `ev()` built from an `evid = 0` row and every chemotherapy arm crashed on `rate = -2` with no modelled duration; that once patched the untreated tumour doubled in days rather than months and saturated its carrying capacity within two months; that the Shiny app embedded a second, different model and needed packages outside the stack; and that of 40 references none carried a usable PubMed link and five described papers that do not exist.

**What the second session added to the v1 diagnosis.** It traced the NaN that destroys every chemotherapy arm to its exact cause. Oxaliplatin was advertised as a two-compartment model but had no peripheral compartment — `V2_OX` and `Q_OX` were declared and never used — so `dxdt_OX1 = -(CL/V1)*OX1 - (Q/V1)*OX1` drained the central compartment at 3.0 h⁻¹ (half-life 14 minutes) with nothing returning. OX1 undershoots zero at 96 h of cycle 1, and `pow(OX_DNA/(IC50+OX_DNA), 1.2)` is then taken of a negative base. Irinotecan had the same missing compartment. It also showed that the anti-VEGF term equalled 0.145 with no bevacizumab given, so the untreated arm carried a permanent drug effect, and that bevacizumab clearance was written as 0.197 L/h against a published 0.207 L/day — a 23-fold error that gave the antibody a 17-hour half-life.

**What was merged.**

* **References.** The second session's set — 168 entries, all PubMed-verified, with 40 clinical trials each as its own entry and at least one PK source per modelled drug — replaces the 56 kept here. `python3 scripts/validate_refs.py colorectal-cancer/crc_references.md` reports `168/168 references verified; 0 need attention` under the author-list fix made in this version.
* **An open structural finding.** Its v2 reproduced TRIBE's response depth (ORR 77 % vs 56 % for the doublet, early shrinkage 90 % vs 63 %, median best change −51 % vs −38 %) and still gained **no** PFS over the doublet (−0.1 months against an observed +2.4). The reason is general and applies to any model in this library that scores RECIST against the running nadir: once both arms regrow at the same rate, the time from nadir to +20 % is independent of how deep the nadir was, so depth cannot convert into time. Expressing the TRIBE result needs a resistance structure in which oxaliplatin covers clones that 5-FU and irinotecan do not — a single pooled resistant clone cannot carry it.

**Mechanisms recorded for the next pass.** The second session's v2 (38 states in hours, 16 arms of 250 virtual patients, 40 of 52 targets within range) was not kept, because this version has the higher pass rate. Four of its parts are worth porting:

1. **Capecitabine and CAPOX**, with the intratumoural thymidine-phosphorylase gain that reconciles capecitabine's low plasma 5-FU exposure with CAPOX's clinical non-inferiority to FOLFOX (Schüller 2000).
2. **Trifluridine/tipiracil**, calibrated against RECOURSE.
3. **An adjuvant MOSAIC arm**, in which only ~38 % of resected patients carry occult micrometastases and the rest are cured at surgery; it reproduced 5-year DFS of 69.6 % on FOLFOX against 66.0 % on observation (73.3 / 67.4 observed).
4. **A toxicity layer** — a Friberg five-state neutrophil chain plus a cumulative oxaliplatin neuropathy state — which reproduced FOLFOXIRI grade 3/4 neutropenia at 49.6 % (50 observed) and grade ≥2 neuropathy at 37.2 % after 12 cycles (~32 observed), and which also showed that a linear Friberg drug slope cannot turn the 1.43-fold SN-38 exposure of UGT1A1\*28/\*28 into the roughly twofold rise in grade 3/4 neutropenia that the clinical data show.

Its class-specific resistance idea is also recorded: the clone that escapes fluoropyrimidine and platinum keeps most of its sensitivity to topoisomerase-I inhibition, which is why irinotecan still works after oxaliplatin failure (Tournigand 2004).

## 6. Files

| File | Status |
|---|---|
| `crc_mrgsolve_model.R` | rebuilt (v2): 32 ODEs, 11 regimens, vpop and RECIST endpoint functions |
| `crc_validation.R`, `crc_validation_output.txt`, `crc_validation_results.csv`, `crc_scenario_summary.csv` | new |
| `crc_shiny_app.R` · `crc_shiny_test.R` | rewritten (9 tabs) · new |
| `crc_references.md` | rewritten: **168/168 verified PMIDs** (merged from the second session; see §5b) |
| `crc_qsp_model.dot/.svg/.png` | 47 tee edges, corrected directions, v2 cluster, re-rendered at 150 dpi |
| `README.md` | v2 description |
| `../scripts/validate_refs.py` | author-list heuristic now requires initials |
| `../site/models_en.json` | summary updated to v2 |
