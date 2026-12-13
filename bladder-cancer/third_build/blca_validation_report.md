# Bladder cancer (urothelial carcinoma) QSP model — validation report (third independent build)

> This build was made by a third run of the validation routine on the same day, without seeing the two builds pushed before it. It is kept in `bladder-cancer/third_build/` as a cross-check. The canonical model is in `bladder-cancer/`.

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), `survival` (KM medians, Cox HRs), shiny `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1.0 (20 "ODEs", never compiled) → **v2.0** (39 ODE states, rebuilt) |
| Verdict | **FAIL → PARTIAL (v2)**. **58/82 checks** pass: structural 7/7, PK 15/15, fitted 12/14, held-out 23/43, falsifier 1/3. The code, PK, fixed point and single-agent calibration are sound. The combination and maintenance trials (EV-302, JAVELIN PFS) and the PD-L1-selected IMvigor211 comparison are only partly reproduced; the misses are listed in §3. References **71/71** verified (v1: 16/41). Shiny **100/100** renders under 5 input sets, and all 8 tabs open in Chromium with 0 output errors. Map re-rendered (180 nodes, 253 edges, 18 clusters). |

---

## 1. v1 as found

| Area | Finding |
|------|---------|
| Code | `mcode()` failed: 14 compartments were listed in `$CAPTURE`. **No number in the v1 directory came from a working model.** |
| Dynamics (patched) | Untreated SLD grew from 55 mm to **1.7 × 10⁴⁶ mm** in a year (SLD was an exponential of tumour-cell ratio). BCG, GC and enfortumab vedotin returned **NaN** (`pow()` of slightly negative amounts). Erdafitinib took every FGFR patient to a single tumour cell, a 100 % cure, against the 40 % ORR it claimed. |
| PK | Pembrolizumab CL was 0.22 **L/h**, 24× the published 0.22 L/day. Erdafitinib had no volume, so mg was read as µg/mL. EV had a single 15-h half-life compartment (label: 3.6 d). Cisplatin and gemcitabine "kill" used arbitrary EC50s. |
| Immunity | CD8 rose with no antigen or checkpoint logic. IO efficacy was a hard-coded `3 × RO` input. |
| Calibration | The "calibration" table was text typed into a data frame. No endpoint (ORR, PFS, OS) was ever computed. |
| Shiny | Ran its own copy of the model. |
| References | 16/41 PMIDs correct. 12 entries matched no paper in PubMed and were removed. |
| Map | Inhibitions drawn as ordinary arrows. Erdafitinib "stimulated" FGFR3 signalling. Risk-factor edges were wrong (e.g. cyclophosphamide → TP53, NAT2 → FGFR3). |

## 2. v2 design

Time unit: day. Tumour size is the RECIST SLD (mm), as in the Claret/Stein TGI framework, so ORR, PFS and OS are read off the trial scale. Each trial is simulated as a virtual cohort (400 patients per arm). The cohort has between-patient variability in SLD0, growth, resistant fraction, immune infiltration, PD-L1, FGFR status, Nectin-4, chemotherapy and marrow sensitivity, and frailty. Scans follow each trial's schedule. Treatment stops at progression (second pass). Medians come from Kaplan–Meier estimates and HRs from Cox models.

1. **PK (15 states)** from labels and population PK:
   - Pembrolizumab (Ahamadi 2017) and atezolizumab (Stroh 2017), each 2-cmt.
   - Avelumab, 2-cmt, t½ 6.1 d.
   - Erdafitinib, CL/F from the label AUC.
   - Enfortumab vedotin ADC 2-cmt → free MMAE.
   - Cisplatin (unbound Pt), gemcitabine (label t½), carboplatin (Calvert CL = GFR + 25) and docetaxel as the 2L chemotherapy proxy.
2. **Tumour (3 states).** TS is sensitive and TR is cross-resistant to chemo, ADC and FGFRi. TD is killed tumour that is still measured and clears with t½ ~10 d, which reproduces delayed shrinkage. Untreated net growth equals KG exactly.
3. **Immunity (6 states).**
   - **Effectors.** Effector CD8 support depends on antigen load (TE50).
   - **Checkpoint signal.** PD-1 signal S = PD-L1 × (1 − RO_PD1)(1 − RO_PDL1), and IFN-γ induces PD-L1. Occupancy uses near-Kd EC50 (0.05 µg/mL), so all three antibodies saturate.
   - **Immune kill.** The kill is a switch (Hill 5), so blockade helps inflamed tumours and not cold ones.
   - **Chemo–immune links.** Gemcitabine depletes MDSC. Drug kill releases immunogenic antigen, weighted most heavily for MMAE.
   - **Fixed point.** The untreated immune state is solved by fixed-point iteration in `$MAIN`. S1: with KG = 0, the drift over 2 years is 4 × 10⁻¹⁶.
4. **Biomarkers and toxicity (7 states).**
   - ctDNA.
   - Phosphate through the FGF23 axis (Dosne 2022). Day-14 phosphate is 5.65 mg/dL, and peak-to-trough fluctuation is 0.04 mg/dL (held out).
   - Friberg neutrophil chain (Friberg 2002 MTT and γ).
5. **Hazards (2).** Death hazard ∝ (viable SLD/50)^β × frailty, plus a small new-lesion hazard.
6. **NMIBC / BCG (6 states).** BCG in the lumen → attached BCG → inflammation (IL-8) → Th1 memory (t½ ~1 y), which lowers the recurrence hazard. The SWOG 8507 maintenance arm is simulated as delivered: only 16 % of patients completed all 7 courses.

**Fitted (14 checks, 16 parameters)**, each against one published number, by bisection on seed 7 and re-checked here on seed 2026:
- Gemcitabine ORR (Stadler 1997).
- GC ORR, OS and neutropenia (von der Maase 2000).
- Gem-carbo ORR and OS (EORTC 30986).
- KEYNOTE-045 chemotherapy ORR and OS, and pembrolizumab ORR.
- EV-301 EV ORR and chemotherapy OS.
- BLC2001 ORR.
- Day-14 phosphate.
- EORTC no-BCG 1-y recurrence.
- SWOG induction RFS.

Two parameter groups were chosen during validation as structural settings rather than fitted to one number:
- The kill switch and antigen limit (NI, A50, TE50). They were set so that checkpoint blockade gives the KEYNOTE-045 pattern: OS benefit with little PFS benefit.
- KG median 0.004/d. With 0.010/d, regrowth was too fast for any chemotherapy PFS target.

## 3. Misses (24/82), recorded rather than tuned away

| IDs | Model | Trial | Interpretation |
|-----|------:|------:|----------------|
| H5–H8, H3 | PFS HR 0.63, OS HR 0.67, EV+P OS 21.6 mo | 0.45, 0.47, 31.5 mo | **EV + pembrolizumab is under-predicted.** The antigen-limited immune term that fixes KEYNOTE-045 and JAVELIN also caps how far IO can extend EV debulking. Additive EV + IO with the current ICD gain does not reach EV-302. The model has no mechanism for the stronger synergy, so this miss is kept. |
| H2, H4 | chemo OS 12.4, ORR 38.8 % | 16.1, 44.4 % | The EV-302 chemotherapy arm: post-progression therapy (EV, IO) is not modelled, so control OS is short. |
| H10 | 0.34 | 0.62 | **JAVELIN PFS HR is too strong**, although the OS HR (0.58 vs 0.69, within CI) and both medians pass. Post-chemotherapy residual disease is small, and in the model IO controls it more completely than observed. |
| F2, F3, H23, H24 | atezo vs chemo in PD-L1 high: OS HR 0.55, ORR +30 pts | 0.87 (NS), +1 pt | **IMvigor211 falsifiers fail.** In the model, PD-L1-high tumours respond better to IO but not to chemotherapy. In IMvigor211, chemotherapy did as well in IC2/3 patients, so PD-L1 is prognostic for chemotherapy too. That link is missing. In the 2L population atezolizumab ORR is 21.8 % vs 15 % observed. |
| H29, H36, H32 | EV-301 PFS HR 0.89, THOR PFS HR 0.97 | 0.62, 0.58 | Third-line PFS HRs: the docetaxel proxy's PFS is right (3.7 mo), but targeted-drug PFS curves are too flat early. The OS HRs for both trials pass. |
| H34 | EV CR 0.5 % | 12 % (EV-201) | The SLD-based CR (≤ 10 % of baseline) is rarely reached under a 40 % Emax ADC kill with a cross-resistant clone. |
| H19, H26, H43 | atezo 1L OS 7.4, erda OS 9.9, gem PFS 6.6 mo | 15.9, 13.8, 4.6 mo | Single-arm medians (small n, selected populations). |
| C10, C11 | 47.8 %, 34.5 % | 40 %, 40.6 % | Fitted on seed 7, re-evaluated on seed 2026: sampling variability at the CI edge. |
| H39, H41 | maint RFS 62 mo; no-BCG 5-y 99 % | 76.8 mo; 78 % | The recurrence hazard is constant. EORTC tables (decaying hazard) and SWOG 8507 (ongoing late recurrence) cannot both be met with one field-risk term. The maintenance/induction ratio passes (1.75). |

## 4. Other checks

- **Shiny** (`blca_shiny_app.R`, 8 tabs): patient profile, PK, tumour & immunity, clinical endpoints (virtual trial, waterfall, KM), scenario comparison (HRs), biomarkers, NMIBC/BCG, about.
  - It sources the model; there is no embedded copy.
  - `blca_shiny_test.R`: 20 outputs × 5 input sets = **100/100** render.
  - Chromium (port 7792): 8 tabs, 11 plots, **0 `.shiny-output-error`**. One console 404 for the slider `strftime` script that the apt-packaged shiny lacks.
  - Note: mrgsolve masks `shiny::req`, so the app calls `shiny::req` explicitly.
- **References**: rebuilt from PubMed records. 71 entries in 15 sections, plus prescribing-information sources for the PK checks. `validate_refs.py`: **71/71**.
- **Map**:
  - Fixes:
    - Tee arrows on all inhibitions.
    - Erdafitinib now inhibits an FGFR1-4 node, with the renal FGF23 → phosphate branch.
    - MMAE → microtubules, SN-38 → TOP1, and gemcitabine → RNR/DNA synthesis and MDSC.
    - BCG attachment → TLR2/4 → inflammation path.
    - Risk-factor edges corrected.
  - Added avelumab, carboplatin and docetaxel. Sacituzumab, nivolumab and dd-MVAC are marked "map only".
  - New cluster mirrors the v2 ODE model, with a legend.
  - Re-rendered to SVG and 150 dpi PNG.

## 5. Reproduce

```bash
cd bladder-cancer/third_build
Rscript blca_mrgsolve_model.R                              # console summary
Rscript blca_validation.R > blca_validation_output.txt     # 82 checks -> blca_calibration.csv (~10 min)
LANG=C.UTF-8 Rscript blca_shiny_test.R                     # testServer, 5 input sets
LANG=C.UTF-8 Rscript -e 'shiny::runApp("blca_shiny_app.R")'
python3 ../scripts/validate_refs.py blca_references.md
```
