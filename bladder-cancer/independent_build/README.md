# Bladder cancer QSP — independent second build (cross-check)

> Two scheduled validation sessions rebuilt this model at the same time on 2026-12-13. The other build landed on main first and is the **canonical v2** (`../blca_mrgsolve_model.R`, report `../blca_validation_report.md`). This directory keeps the second, independently written build as a cross-check. It shares no code with the canonical build. Section 6 of `../blca_validation_report.md` compares the two.

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 ("20 compartments", never compiled) → independent build "v2b" (31 ODE states) |
| Verdict | **FAIL → PASS (v2)**, with the misses listed below. **49/63 checks** pass: structural 9/9, PK 13/13, fitted 9/11, held-out 16/26, falsifier 2/4. References **58/58** verified (v1: 16/41). Shiny **66/66** renders under 4 input sets plus the virtual-trial tab; 8/8 tabs open in Chromium with no output errors. (The map fixes of this build were superseded by the canonical build's map.) |

---

## 1. v1 as found

| Area | Finding |
|------|---------|
| Code | `mcode()` failed: 14 compartments listed in `$CAPTURE`. **No number in the v1 directory came from a working model.** |
| Steady state | Patched to compile, the untreated model had no fixed point: CD8 fell from 2.5 to 1.8, PD-L1 rose from 0.20 to 0.56, and FGFR3 signalling decayed to 10⁻⁷⁸ in FGFR3 wild-type patients. **SLD went from 55 mm to 4.3 × 10⁴ mm by day 90 and 1.7 × 10⁴⁶ mm at one year**, because SLD grew exponentially in proportion to the tumour-cell ratio. |
| Numerics | The GC arm returned **NaN on day 1**: cisplatin and gemcitabine doses in mg were read as µg/mL. BCG (treated as systemic) took the metastatic tumour from 10⁸ to 179 cells in 24 h, then went NaN. The EV arm went NaN before one year. The cause was a hard `if (TumBurd < 1) dxdt = 0` switch. |
| PK units | Pembrolizumab and atezolizumab clearances were per hour, not per day (0.22 L/h against 0.22 L/d), so the pembrolizumab trough was 0.02–0.1 µg/mL instead of about 25. Erdafitinib t½ was 12 h (label: about 59 h). The EV "concentration" was the amount in mg compared with an EC₅₀ in µg/mL. |
| Regimens | GC was given as both drugs on day 1 of a q3w cycle. The cited von der Maase schedule is gemcitabine d1, 8, 15 + cisplatin d2 q28d. SWOG 8507 maintenance was coded as 3 doses 3 weeks apart; the trial gave 3 weekly instillations at months 3, 6, 12, 18, 24, 30 and 36. |
| Efficacy | Erdafitinib eradicated the tumour (10⁸ → 1 cell) in every FGFR3-altered patient, although the trial ORR was 40 %. The "ORR" and "Emax" values in the calibration table were never compared with any model output. |
| Shiny | Embedded its own copy of the model, so it could not track the R file. |
| References | 16/41 PMIDs correct. 25 pointed to unrelated papers (e.g. "Immune characterization of the bladder TME" → a pigeon spike-LFP study; the NCCN guideline → a whey-protein emulsion paper). |
| Map | Erdafitinib was drawn as *activating* FGFR3 signalling. No inhibitory edge had a tee arrowhead. "Tumour cells → PD-L1" was labelled IFN-γ induction. FGFR3 signalling was drawn as causing erdafitinib kill. Sacituzumab govitecan was shown as current although its urothelial indication has been withdrawn. |

## 2. v2 design

The structural decisions are listed in the header of `blca_mrgsolve_model.R`.

1. **Time in days and real PK.**
   - Unbound cisplatin: CL 35.5 L/h (Urien 2004).
   - Gemcitabine → intracellular dFdCTP, with saturable formation (Grunewald 1991).
   - Pembrolizumab: Ahamadi 2017 two-compartment model. t½ 25.8 d; trough 28.5 µg/mL.
   - Atezolizumab: Stroh 2017. Vss 6.91 L; t½ 26.6 d.
   - Erdafitinib: label values. t½ 55 h; Css 920 ng/mL; free-drug FGFR occupancy from Perera 2017.
   - EV ADC with MMAE release: Cmax 29 µg/mL, MMAE 5.5 ng/mL.
2. **Exact untreated fixed point.** With growth set to 0, drift is 1.8 × 10⁻⁸ over 2 years (S1). The immune kill that exists at baseline is built into gross proliferation, and the drug-damaged transit pools start at their steady state.
3. **Tumour.** Sensitive and regimen-resistant clones feed a three-stage damaged-cell transit (Simeoni 2004), and SLD is computed from it. Kill comes from unbound cisplatin, dFdCTP, docetaxel, EV × Nectin-4 sensitivity, and FGFR3 addiction (only when FFG > 0).
4. **Immune system.** Effector and exhausted CD8 cells, Treg, IFN-γ and PD-L1 are modelled. Pembrolizumab blocks PD-1, so both PD-L1 and PD-L2 signalling stop. Atezolizumab blocks PD-L1 only, so PD-L2 signalling continues. Drug-induced cell death primes effectors (immunogenic cell death), and chemotherapy is also lymphotoxic.
5. **Biomarkers and NMIBC.**
   - Serum phosphate follows Dosne 2022: near-linear in exposure and close to its maximum by day 14 (P11, P12).
   - An NMIBC module covers the bladder lumen, urothelium-attached BCG (fibronectin), a sensitisation memory state, local Th1 inflammation, NMIBC burden and NMP22. Repeated instillations amplify the response (S8, consistent with the urinary IL-2 data).
6. **Endpoints from a virtual population.** Patients vary in growth, chemosensitivity, EV sensitivity, immune kill, PD-L1, FGFR3 dependence and baseline SLD.
   - ORR is the best response on q8w scans up to week 52.
   - PFS uses RECIST progression (≥ +20 % and ≥ +5 mm from nadir) or death.
   - OS uses the hazard h = H0 · exp(0.0095 · SLD0) · (SLD/SLD0)^γ, where 0.0095 per mm comes from Kerioui 2022.
   - Treatment stops at progression: each trial is simulated twice, once to find progression and once with dosing stopped there.

Fitted parameters are re-fitted by `blca_calibrate.R` on a separate 300-patient population (seed 31), each to one published number:
- H0 ← BSC OS 4.6 mo
- KG ← docetaxel PFS 3.3 mo
- S_DOC ← docetaxel ORR 11.4 %
- cisplatin/dFdCTP scale ← GC ORR 49 %
- KIMM ← pembrolizumab ORR 21.1 %
- EMAX_EV ← EV ORR 40.6 %
- KE_ERD ← erdafitinib ORR 40 %
- EMAX_PI ← Pi 5.5 mg/dL on day 14
- KGN ← 1-year recurrence 61 %
- K_BCG ← SWOG induction RFS 35.7 mo
- γ ← GC OS

Every other value is either sourced or marked [A] in `$PARAM`.

## 3. Misses (14/63), recorded rather than tuned away

| ID | Model | Trial | Interpretation |
|----|------:|------:|----------------|
| C5, C6 | 0.29 / 0.47 | 0.21 / 0.41 | Fitted to 0.21 and 0.41 in the calibration population (seed 31). In the independent 400-patient validation population they come out 5–7 points high. Immune response sits in the tail of a wide KIMM distribution (ω = 1.2), so it is sensitive to sampling. This is a real identifiability weakness. |
| H-KN4, H-KN5, H-EV1, H-ERD1, H-ERD3, H-EVP2 | PFS 4.3 / 9.2 / 10.7 mo | 2.1 / 5.55 / 5.6 mo | **The main structural gap.** The model progresses only through SLD growth. In trials, a large share of progression events are new lesions or non-target progression, so the model over-predicts PFS for every non-chemotherapy arm. It also cannot reproduce the "early progression, durable tail" PFS of checkpoint inhibitors (KEYNOTE-045 PFS HR 0.98 against an OS HR of 0.73). Next step: a new-lesion hazard proportional to viable burden. |
| H-ERD5 | OS HR 0.33 | 0.64 | Follows from H-ERD1: erdafitinib PFS is too long, so its OS benefit is too large. |
| H-ATZ1 | 0.27 | 0.15 | Sparing PD-L2 makes atezolizumab only slightly weaker than pembrolizumab (H-ATZ2 passes). Most of the gap between IMvigor210/211 and KEYNOTE-045 is not explained by the mechanism. |
| H-GC3 | 5-y OS 1.5 % | 13 % | There is no cure or long-term-control state in metastatic disease, and no post-progression therapy. The hazard rises without limit after progression. |
| F1, F2 | OS HR 0.57; PFS 11.0 mo | 0.86 (NS); 8.3 mo | **Falsifier failed.** GC + pembrolizumab is predicted to be strongly synergistic, but KEYNOTE-361 was negative. EV + pembrolizumab (EV-302) is predicted well (ORR 0.64 vs 0.68; OS 28.9 vs 31.5 mo; OS HR 0.44 vs 0.47). The model cannot yet tell the two combinations apart. Chemo lymphotoxicity (LTOX, an assumption) is too weak, or EV-specific immunogenic cell death (A_ICD is shared) is needed. |
| H-NM1 | RFS not reached | 76.8 mo | SWOG maintenance is over-predicted: repeated instillations with the sensitisation state eradicate residual disease in most patients. The memory decay (K_DS, about 6 months, an assumption) is probably too slow, or BCG resistance is missing. |

What passes is still informative. The GC PFS (7.4 vs 7.7 mo), KEYNOTE-045 OS HR (0.77 vs 0.73), EV-301 OS and PFS HRs, EV-302 ORR, OS, PFS HR and OS HR, and the THOR OS medians are all held-out predictions.

## 4. Other checks

- **Shiny**: 16 outputs × 4 input sets plus the virtual-trial outputs, all rendered (66/66). The four input sets were:
  - EV + P, typical patient;
  - GC with a large, fast-growing, chemosensitive tumour, on BCG induction;
  - erdafitinib 9 mg in an FGFR3-dependent patient;
  - an extreme set: every slider at its limit, with pembrolizumab, for 36 months.

  The app was launched on port 7791 and every tab was clicked in headless Chromium: 0 `.shiny-output-error` elements, and the only console message was a favicon 404. One bug was fixed along the way: `mrgsolve::req` masks `shiny::req`.
- **References**: rebuilt from PubMed records, 58 entries in 8 sections. Each entry is annotated with the parameter or check it supports. `scripts/validate_refs.py`: 58/58 OK.
- **Map**: this build's map edits were not kept; the canonical build's map (132 nodes, 21 inhibition edges) is on main. The edits made here were:
  - Fixed: erdafitinib now inhibits FGFR3 signalling (tee arrowhead) and acts through an addiction-apoptosis edge. All suppressive edges have tee arrowheads.
  - Fixed: the PD-L1 induction label; anti-PD-1 and anti-PD-L1 now act at different targets, with PD-L2 spared by anti-PD-L1.
  - Added: fibronectin-mediated BCG attachment; erdafitinib → serum phosphate; sacituzumab govitecan marked as map-only.
  - Added cluster 12, which mirrors the 31 ODE states.
  - Re-rendered to SVG and 150 dpi PNG.

## 5. Reproduce

```bash
cd bladder-cancer/independent_build
Rscript blca_mrgsolve_model.R                                  # console summary (~5 min)
Rscript blca_validation.R > blca_validation_output.txt         # 63 checks -> blca_calibration.csv (~8 min)
Rscript blca_calibrate.R                                       # re-fit the [F] parameters (~8 min)
LANG=C.UTF-8 Rscript -e 'shiny::runApp("blca_shiny_app.R")'
python3 ../scripts/validate_refs.py blca_references.md
```
