# ACC QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1 (2026, 52 compartments) → **v1.1** (this validation: same structure, recalibrated tumour pharmacology + a virtual-trial layer) |
| Verdict | **v1: partial.** It compiled, reproduced its own published output exactly, had a genuine fixed point and 44 of 46 references correct — but its tumour pharmacology had never been held to a response rate, two citations were wrong (one of them reversed its paper's conclusion), the tumour's secretory output was normalised to its own baseline volume, six map labels named ODE states that do not exist, and the headline free-cortisol result was reported against an over-replaced control. **v1.1 passes**: 37 of 38 calibration targets are within range, the single miss is recorded, and all 39 Shiny outputs render in 12 tabs. |

## 1. What was checked, and how

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript acc_reference_run.R` from a clean container (R and mrgsolve installed from scratch). | v1 ran end to end in 33 s and reproduced `acc_reference_output.txt` byte for byte. No parse, compile or runtime error. |
| ODEs | Read line by line against the units declared in the header; 400-day no-drug run to test the fixed point; closed-form checks of the depot and of etoposide AUC. | Baseline is a true fixed point (max relative drift of the non-tumour states over 400 days: **0.003**). Units consistent. Three structural issues found (§2). |
| Calibration | New: 38 targets covering PK, hormone axis, induction, toxicity and the published response rates, recomputed by `acc_validate()` into `acc_calibration.csv`. | **37 / 38** within range. The miss is listed in §4. |
| Shiny | All **39** outputs forced in `shiny::testServer` under 4 input sets (156 forced renders), then the app launched and every tab opened in headless Chromium with the virtual-population and virtual-trial buttons clicked. | 0 errors, 0 `shiny-output-error`, 0 page errors. One cosmetic defect found and fixed (§2). |
| Map | Every `[ODE: X]` label cross-checked against the compartment list; inhibition semantics (`arrowhead=tee`) and edge directions reviewed cluster by cluster; re-rendered to SVG and 150 dpi PNG. | 6 labels named states that do not exist (§2). Inhibition semantics were correct throughout — no `dir=back` or colour-only inhibition. 213 nodes, 20 clusters, 299 edges. |
| References | `python3 scripts/validate_refs.py adrenocortical-carcinoma/acc_references.md` against PubMed E-utilities, plus a manual read of the abstracts behind every calibration number. | v1: 44/46. v1.1: **46/46**. |

## 2. Defects found

### Calibration (the substantive one)

1. **The tumour pharmacology had never been compared with a response rate.** The cytotoxic, mitotane and immune kill slopes were asserted, not fitted, and the file only produced single deterministic trajectories — which cannot be compared with an ORR at all. Checked against the trials, v1 was far too strong: EDP-M reached −38 % and pembrolizumab −44 % in a median patient, while mitotane monotherapy could never shrink a tumour at any exposure (ORR 0 % against the reported 20.5 %).
2. **No population layer existed**, so the exposure-response relationship that motivates the whole 14 mg/L target (Terzolo 2013, Megerle 2019) could not be tested.

### ODEs

3. **Tumour secretory output was normalised to the patient's own baseline volume** (`TFRAC = 2·TUM/(TUM + TUM0)`), so a 50 mL tumour and a 1,500 mL tumour produced the same cortisol at t = 0. Replaced with a fixed reference volume `TUMREF = 120 mL`, so secretion and IGF2 release scale with absolute burden.

### Reporting

4. **The free-cortisol result was expressed against an over-replaced control.** "Free cortisol falls to 35 % of control" used hydrocortisone 20 mg/day without mitotane as 100 %, but that control is itself ~2.2× healthy endogenous production (10 mg/day). Against healthy production the same patient sits at **78 %**, and the "corrective" 50 mg/day dose sits at **188 %**. Both denominators are now printed and the README says which one to read.

### Map

5. **Six `[ODE: …]` labels named states that do not exist**: `CEST`, `FCHOL`, `HCC`, `MITCNS`, `NEUT`, and a node labelled `[ODE: cortisol-driven]`. Corrected to the real compartments (`MITN`, `HCG`, `CIRCN`, `FATKG`) or relabelled as conceptual nodes that are not ODE states.

### Shiny

6. **The regimen dropdown rendered `6<U+2192>4<U+2192>3`** in Chromium: the arrow glyph inside a `selectInput` choice name did not survive encoding. Replaced with ASCII.
7. The calibration tab recited hard-coded numbers; it now reads `acc_calibration.csv`, so it cannot drift away from what the model produces.

### References

8. **#16 (Puglisi 2019, PMID 31684071)** carried a fabricated title that *reversed the paper's finding* — "Decreased Plasma Mitotane Levels Are Associated with Improved Recurrence-Free Survival" against the real "Mitotane Concentrations Influence the Risk of Recurrence in Adrenocortical Carcinoma Patients on Adjuvant Treatment" — with the wrong author list. Corrected from the PubMed record.
9. **#29 (SIRAC sunitinib trial)** pointed at PMID 22851488, "Vasomotor symptoms and insulin resistance in the study of women's health across the nation". Corrected to **22837187**.

## 3. What changed in v1.1

- **Recalibrated kill slopes** (all marked `[CAL]` in the file): `SLPETO` 0.35 → 0.105, `SLPDOX` 0.55 → 0.165, `SLPCIS` 0.60 → 0.180, `SLPSZ` 0.030 → 0.009, `SLPMIT` 0.010 → 0.013, `SLPIMM` 0.010 → 0.0035, `EMAXPD1` 2.2 → 7.0.
- **New virtual-trial layer** in the model file: `acc_population()`, `acc_trial_arm()`, `acc_arm_summary()`, `acc_recist()`. Variability is placed where it physically lives — adipose mass and clearance (mitotane exposure), Gompertz rate and baseline burden (natural history), drug-sensitivity multipliers, a **bimodal immune phenotype** (~18 % hot: MSI-H/MMR-D, high TMB, T-cell infiltrated) and cortisol secretion. Arms within a trial share the same patients.
- **New `acc_validate()`** writing `acc_calibration.csv` (38 targets, each with range, observed value, source and whether it was used for calibration or is a prediction).
- **New §J and §K** in `acc_reference_run.R` and the README: virtual trials and the calibration table.
- **New Shiny tab 12** (virtual trials: waterfall, summary vs observed, subgroup splits); tab 11 now reads the calibration CSV.
- Explicit `SECRETOR` in every scenario, so the scenario table and the narrative sections describe the same patients.

## 4. Calibration results (37 / 38)

Full table: [`acc_calibration.csv`](acc_calibration.csv). Selected rows (model vs observed):

| Group | Target | Model | Observed |
|---|---|---|---|
| PK | Apparent Vss at 22 kg adipose | 5,966 L | 6,086 L, CV 81.5 % (Arshad 2018) |
| PK | Terminal t½, uninduced / induced | 86 / 39 d | 18-160 d (Corso 2021) |
| PK | Css ratio obese/lean at day 480 | 1.00 | BMI is a covariate on V, not on CL/F |
| PK | Time-to-target ratio obese/lean | 5.5× | first TDM advised day 16 (Arshad 2018) |
| Kerkhofs | Median max plasma at 12 wk, high / low start | 17.7 / 10.9 mg/L | 14.3 / 11.3 (Kerkhofs 2013) |
| Hormone | CBG / SHBG fold rise | 1.81 / 1.75 | ~2-fold (Nader 2006) |
| Hormone | Hydrocortisone CL fold increase | 2.37 | requirement roughly doubles (Chortis 2013) |
| Hormone | Free cortisol, HC 20 mg/d + mitotane, vs healthy | 78 % | sub-replacement |
| Hormone | Residual adrenal cortex after 1 y | 10.6 % | near-universal insufficiency |
| FIRM-ACT | EDP-M / Sz-M ORR | 17.5 / 3.1 % | 23.2 / 9.2 % (Fassnacht 2012) |
| FIRM-ACT | EDP-M / Sz-M median PFS | 123 / 62 d | 152 / 64 d |
| Megerle | Mitotane monotherapy ORR / PFS | 13.8 % / 168 d | 20.5 % / 125 d (Megerle 2019) |
| Megerle | Median PFS, ever ≥ 14 mg/L minus never | +72 d | longer OS above 14 mg/L, HR 0.42 |
| Natural history | Untreated ORR / median PFS | 0.6 % / 36 d | 0 % / ~1.5 months |
| Raj / Habra | Pembrolizumab ORR | 27.5 % | 23 % (Raj) / 14 % (Habra) |
| Raj / Habra | ORR, non-secreting minus secreting | +28.9 pp | hypercortisolism depletes TILs (Landwehr 2020) |
| GALACTIC | Linsitinib ORR; PFS vs placebo | 0.6 %; +9 d | 3 %; no benefit (Fassnacht 2015) |

**Emergent, not fitted.** Nothing in the model ties outcome to 14 mg/L; the Hill function on effect-site concentration (EC50 16 mg/L, n = 3) is the only mechanism, and the threshold-like exposure-response falls out of it: in the monotherapy arm, 15.2 % ORR and 176 d median PFS among patients who reached 14 mg/L against 0 % and 104 d among those who never did. The same is true of the pembrolizumab subgroups (non-secreting 42.3 % vs secreting 13.4 %; immune-hot 83.3 % vs cold 11.3 %).

## 5. The miss, the weak passes and the limitations

**Miss (1).** *Kerkhofs 2013, high-dose start, proportion reaching ≥ 14 mg/L by 12 weeks:* model 79 %, trial 10/20 = 50 %. The model gives every patient the full 6 g/day for six weeks; the trial allowed dose reductions and interruptions for toxicity, which the model does not have. Left as a recorded miss rather than widening the band.

**Weak passes.**
- FIRM-ACT ORRs sit below the point estimates (17.5 vs 23.2 %; 3.1 vs 9.2 %) and the EDP-M PFS is 29 days short of 5.0 months.
- Mitotane monotherapy (13.8 % vs 20.5 %) is matched only by giving that cohort its own, more indolent virtual population (k_grow median 0.0024/day, 110 mL) than the FIRM-ACT one (0.0042/day, 350 mL). This is defensible — Megerle's cohort reported low tumour burden and late recurrence as the predictors — but it is also an honest statement that **one population could not match both response rates at once**.
- Pembrolizumab ORR (27.5 %) is above Raj (23 %) and well above Habra (14 %); the median PFS (141 d) is longer than Raj's 2.1 months because the model has no death or dropout.
- The deterministic reference patient now progresses on every regimen (EDP-M best −11.3 %). That is the median patient, not a failure: the responders are in the tail, which is exactly why the virtual-trial layer was needed.

**Limitations (unchanged or new).**
- `FM3A4ETO = 0.35` (the size of the etoposide interaction) is still inferred, not measured — the first parameter that real data should replace.
- `KPFAT = 203 L/kg` is back-calculated from the reported apparent Vss, not a measured tissue partition.
- No circadian rhythm; cortisol is a daily mean with thrice-daily hydrocortisone input.
- No overall survival, no death or dropout, so long PFS values are optimistic.
- No dose reductions, interruptions or adherence — the direct cause of the one miss.
- Radiotherapy, resection status (R0/R1/R2), locoregional therapy and later lines (cabozantinib, temozolomide) are on the map but not in the ODEs.

## 6. Files changed

| File | Change |
|------|--------|
| `acc_mrgsolve_model.R` | Recalibrated kill slopes; `TUMREF` added and used in `TFRAC`; virtual-trial layer and `acc_validate()` added; explicit `SECRETOR` in every scenario (52 ODEs, 149 parameters, 18 scenarios) |
| `acc_calibration.csv` | **New**: 38 targets, 37 within range |
| `acc_validation_report.md` | **New**: this report |
| `acc_reference_run.R` | §E reports both denominators for free cortisol; new §J (virtual trials) and §K (calibration table) |
| `acc_reference_output.txt` | Regenerated (run time ~5 min) |
| `acc_shiny_app.R` | New tab 12 (virtual trials); tab 11 reads `acc_calibration.csv`; arrow glyph fixed; 39 outputs, 12 tabs |
| `acc_qsp_model.dot/.svg/.png` | 6 ODE labels corrected; re-rendered (213 nodes, 20 clusters, 299 edges) |
| `acc_references.md` | #16 title and authors corrected, #29 PMID corrected → 46/46 verified |
| `README.md` | All quoted numbers regenerated; §J, §K and the validation summary added; limitations extended |
