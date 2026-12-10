# Acute Lymphoblastic Leukemia QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-10 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and executed), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (2026-07-01) → **v2.0** (this validation) |
| Verdict | **v1: fail.** The model compiled and every scenario produced output, so the file looked healthy, but normal haematopoiesis had no steady state (with no disease and no drug the ANC drifted +21 % and platelets +60 %), PEG-asparaginase activity was a factor of 1000 too high and plasma asparagine could not fall below 3.2 µM, an intrathecal methotrexate dose in mg was written straight into a compartment read as mg/L, there was a single leukaemic clone so every treated scenario was cured and no relapse was possible, the script needed an undeclared package and the Shiny app needed three. **v2 passes** the checks below; §4 lists the targets it still misses. |

## 1. What was checked

| Area | Method |
|------|--------|
| Code | v1 was run as shipped (`Rscript all_mrgsolve_model.R`), then each defect was isolated with a diagnostic script. v2 runs end to end: 15 scenarios plus the calibration suite, `Rscript all_mrgsolve_model.R`. |
| ODEs | Steady state of the host model over one year with no disease and no drug; unit consistency (days; mg and µg; mg/L, µg/L, pg/mL; µM; 10⁹/L); every parameter either sourced or marked `ASSUMED`. |
| Calibration | 54 targets from the PK literature, CPIC, and the DFCI/COG, CALGB 8811, GIMEMA LAL1509, TOWER, INO-VATE and ELIANA trials, written to `all_calibration.csv` by `all_validate()`. |
| Shiny | All 15 outputs rendered in `shiny::testServer` for three different scenarios, then the app was launched and all 8 tabs were viewed in headless Chromium (no `shiny-output-error`, no page errors). |
| Map | Every edge reviewed for direction and inhibition semantics and for agreement with the ODE model, then re-rendered to SVG and 150 dpi PNG. |
| References | `python3 scripts/validate_refs.py acute-lymphoblastic-leukemia/all_references.md`: each PMID fetched from PubMed and compared with its cited title. |

## 2. Defects found in v1

### Code

1. **`library(patchwork)` was never available.** The script stopped on line 44 before building the model, so the file as committed had never been run to completion in this repository.
2. The Shiny app required **`shinydashboard` and `DT`**, neither of which is in the library's declared stack, and it `source()`d the model file, which at that time executed all ten scenarios and wrote a PNG on startup — so the dashboard could not start at all.

### ODEs

3. **Normal haematopoiesis had no steady state.** The Friberg chain was written with a *zero-order* production term, `dxdt_ANC_prol = ANC_base*FB*marrow_space*(1-E) - ktr*ANC_prol`, instead of the proliferation term `ktr*Prol*(1-E)*FB`. Its fixed point is therefore `ANC_base/ktr`, not `ANC_base`: with no leukaemia and no drug the ANC drifted from 3.0 to 3.63 ×10⁹/L and platelets from 200 to 320 ×10⁹/L over four months. Every cytopenia the model reported was measured against a moving baseline.
4. **Marrow crowding was applied inside the feedback loop**, where a feedback exponent of 0.17 amplifies any sustained production deficit by 1/0.17 ≈ 5.9. The combination was never a consistent set point.
5. **PEG-asparaginase activity was 1000-fold too high.** `ASP_C1 = ASP_cent/ASP_V` with `ASP_V = 3.0` L was labelled IU/mL; a 2250 IU dose gave 1111 IU/mL where the measured peak is 1–2 IU/mL (Avramis 2002).
6. **Plasma asparagine could not be depleted.** With a zero-order appearance of 25 µM/day against a saturable removal term the nadir was 3.2 µM, whereas therapeutic asparaginase activity drives asparagine below 1 µM — the entire pharmacological basis of the drug.
7. **The intrathecal methotrexate dose was a unit error.** `ev(amt = 12, cmt = "MTX_CSF")` put 12 mg into a state whose value was read directly as mg/L, giving a CSF concentration of 12 mg/L (26 µM) instead of the ≈200 µM that 12 mg in 130 mL of CSF produces. The CSF compartment was also not mass-balanced with plasma: a rate constant on a plasma *amount* fed a *concentration*.
8. **There was only one leukaemic clone.** Resistance appeared only as fixed flags (`CD19_intact`, `CD22_intact`, `T315I`), so a regimen either worked for the whole burden or did not. Every treated scenario drove the burden to 10⁻²⁰ % and stayed there; relapse, MRD-driven outcome and antigen-negative escape — the three things that dominate ALL outcome — could not occur. The header advertised a "relapse hazard" that does not exist in the code.
9. **No extinction floor.** The burden is a continuous variable, so 10⁻³⁰ % of a marrow (far less than one cell) regrew whenever treatment stopped; conversely nothing distinguished cure from very deep remission.
10. **Vincristine disposition was too shallow** (24-hour concentration 0.26 ng/mL against a reported terminal half-life of 24–85 h), and **the TGN scale was arbitrary**: `TGN_EC50 = 15` in "arbitrary units" with a steady-state TGN of 1.7, so the thiopurine arm could not be compared with the CPIC data it cited.
11. **The TPMT/NUDT15 shunt was too weak**: dividing by `TPMT_mult*NUDT15_mult + 0.02` with the two factors averaged gave a poor metaboliser only 1.8× the TGN of a normal metaboliser, against the ~10× in the CPIC guideline.
12. **CAR-T expansion was unbounded and antigen-blind.** Expansion was driven by total blast burden rather than by CD19 that the cells can see, with no homeostatic ceiling, so a CD19-negative escape scenario produced 7×10¹³⁹ cells/µL and an IL-6 of 2×10¹⁴⁴ pg/mL.
13. **CRS was graded on raw IL-6** while tocilizumab was modelled as reducing "downstream CRS, not IL-6 level itself" — a comment with no code behind it; the flag did nothing.

### Mechanistic map

14. **Six edges were the wrong way round or the wrong sign:** `Asn_plasma -> ProteinSyn` drawn as activation of a node labelled "protein synthesis block"; `MP_C -> XO` (xanthine oxidase inactivates 6-MP, not the reverse); `TPMT -> TGN` and `NUDT15 -> TGN` drawn as activations although high enzyme activity *lowers* TGN; `CART_tissue -> CD19` labelled "antigen-driven expansion" with the arrow pointing from the cells to the antigen; and an endpoint cascade `MRD -> CR -> MRDneg` in which measurable residual disease causes complete remission.
15. **Inhibition was drawn as a red "−" label** rather than a tee arrowhead, so sign information was carried only by text.
16. **Nothing connected the map to the ODE model**, and the marrow-crowding term, the two-clone structure and the CNS seeding flux were absent.

### References

17. **0 of 48 entries could be verified** by `scripts/validate_refs.py`, and 6 of them had no PMID at all. The PMIDs that were present turned out to be correct — the file's citation layout (`Authors. *Journal* Year. Title.`) simply defeats the checker, which expects the title in the second position. The file was rebuilt in the checked format rather than left as a permanent false alarm.

## 3. Changes made (v2)

**Model rewritten: 31 ODE states, time in days, every host state starting at its own steady state.**

- **Haematopoiesis.** Friberg transit chains for neutrophils (proliferative pool + 2 transits + circulating) and platelets (proliferative pool + 1 transit + circulating), written with the proliferation term, so with no disease and no drug the drift over a year is exactly zero. Marrow crowding enters as the *set point* of the feedback, `(ANC_base·niche)/ANC`, where `niche = 1 − f_crowd·blast/100`: the equilibrium is then `ANC_base·niche` for any feedback exponent. An 85 % blast infiltrate gives ANC 0.65 ×10⁹/L and platelets 54 ×10⁹/L at diagnosis, which is what is reported.
- **Two competing clones.** A drug-sensitive clone `BL_S` and a resistant or antigen-low clone `BL_R` share one logistic niche. The resistant clone has its own chemotherapy, steroid, TKI, CD19 and CD22 sensitivities, so MRD, molecular remission, antigen-negative escape and relapse are all emergent rather than flags. A clone below one leukaemic cell (10⁻¹⁰ % of the marrow) cannot regrow, which is what separates cure from deep remission.
- **PK rewritten where it was wrong:** vincristine as 3 compartments (terminal half-life 26 h), methotrexate as 3 compartments plus a mass-balanced CSF compartment of 0.13 L with a plasma-to-CSF clearance and bulk-flow removal (intrathecal 12 mg now gives 195 µM, HD-MTX gives 1.5 µM in CSF and 0.6 µM in plasma at 48 h), asparaginase activity in IU/mL with the 1000-fold error removed, TGN on the pmol/8×10⁸ RBC scale that CPIC uses, and separate ponatinib parameters.
- **Asparagine** as a saturable deamidation (Michaelis constants for both enzyme activity and substrate), giving a nadir of 0.4 µM while activity is above 0.1 IU/mL and recovery once it falls below.
- **CAR-T kinetics** driven by *visible* CD19 (`CD19_expr·S + CD19_expr_R·R`), with blood and marrow compartments, trafficking in both directions, a homeostatic ceiling and a persistence term: peak in blood on day 8, still detectable at 6 months.
- **CRS** as IL-6 production from CAR-T and BiTE engagement with saturating kinetics, and a separate IL-6-receptor signalling output: tocilizumab blocks the receptor, which *raises* measured IL-6 while lowering the grade, as observed.
- **A virtual population** (`all_vpop()`): lognormal variability on growth rate, drug sensitivity, blast burden, T-cell fitness and IL-6 production, plus a mixture for the resistant subclone — present in only a fraction of patients, and when present already a sizeable part of the burden. That mixture is what lets the model reproduce the response *rates* of the relapsed/refractory trials.
- **15 scenarios**: natural history, paediatric SR and HR induction, adult induction, dasatinib + steroid, ponatinib for T315I, blinatumomab, inotuzumab, CAR-T, CD19-negative escape, three maintenance scenarios (TPMT normal, poor metaboliser at full dose, poor metaboliser at 10 % of the dose), CNS-positive disease, and blinatumomab after antigen escape. `all_validate()` writes 54 calibration targets to `all_calibration.csv`.

**Shiny app rewritten.** It sources the model file — which no longer runs anything on load — and uses only shiny, mrgsolve, ggplot2, dplyr and tidyr. Eight tabs: patient profile · drug PK · leukaemic burden and MRD · haematologic toxicity · immunotherapy and CRS · clinical endpoints · virtual population · calibration. All outputs were exercised in `testServer` and all tabs viewed in a browser.

**Map.** The six reversed or wrongly signed edges corrected, inhibition redrawn with tee arrowheads, chained edges split so the cluster-head warnings disappear, tocilizumab's effect on measured IL-6 added, CNS seeding and antigen-loss selection pressure added, and two new clusters: ⑯ the two-clone burden with the marrow-space and extinction terms, and ⑰ the 31 ODE states of the model. 129 labelled nodes, 17 clusters, 178 edges; 9,109 × 6,265 px at 150 dpi.

**References rebuilt:** 82 entries in 15 sections, 82/82 verified against PubMed, each annotated with the parameter or calibration target it supports. Fourteen calibration sources that v1 did not cite were added (Avramis 2002, Shapiro 1975, Yang 2008, Bostrom 2003, Mitchell 2005, Evans 1998, Larsen 2016, Brave 2008, Cortes 2012, Porkka 2008, Topp 2015, Hay 2017, Teachey 2016, Singh 2021, among others).

## 4. Calibration result

Full table in `all_calibration.csv` (54 targets).

Matches:

- **Self-consistency:** zero drift of the ANC and platelet chains over a year with no disease and no drug.
- **PK:** vincristine peak 50 ng/mL and terminal half-life 26 h; dexamethasone 10 mg oral Cmax 59 ng/mL at 2.6 h; PEG-asparaginase 2500 IU/m² peak 1.54 IU/mL and 0.78 IU/mL on day 14; asparagine 50 µM at baseline and 0.43 µM at nadir; HD-MTX 52 µM at the end of a 24-hour infusion, 0.63 µM at 48 h, 1.5 µM in CSF; intrathecal 12 mg giving 195 µM in CSF and 3.8 µM at 24 h; dasatinib 140 mg Cmax 75 ng/mL; ponatinib 45 mg daily steady-state Cmax 58 ng/mL; inotuzumab 272 ng/mL; blinatumomab 223 pg/mL at steady state.
- **Thiopurine pharmacogenetics:** steady-state TGN 222 pmol/8×10⁸ RBC on 75 mg/m²/day in a normal metaboliser; 8.3× that in a TPMT poor metaboliser at the same dose, with the ANC driven to zero; at 10 % of the dose the poor metaboliser sits at 0.83× the normal metaboliser's TGN with an ANC nadir of 0.69 — the arithmetic behind the CPIC recommendation, reproduced rather than assumed.
- **Presentation:** ANC 0.65 and platelets 54 ×10⁹/L with an 85 % infiltrate; untreated progression from 1 % to 25 % marrow blasts in 42 days.
- **Trials:** paediatric induction CR 99 % (96–99 %) with 36 % febrile neutropenia (20–40 %); adult CALGB 8811-like induction CR 90.5 % (80–90 %); dasatinib + steroid CR 97 % at day 85 (97–100 %); blinatumomab CR/CRh 41 % (TOWER 44 %); inotuzumab CR/CRi 86.5 % (INO-VATE 81 %); CAR-T remission 84 % (ELIANA 81 %) with grade ≥3 CRS 43 % (47 %), relapse within 12 months 38 % (≈41 %), peak expansion on day 8 (≈10) and persistence at 6 months.
- **Mechanism checks:** CAR-T against a CD19-negative clone leaves 13 % marrow blasts at day 28 and progresses; blinatumomab after CD19-negative relapse leaves 95 %; ponatinib clears a T315I clone that dasatinib does not (0.00 % vs 86 % at day 85); intrathecal methotrexate clears the CNS sanctuary (0.10 vs 11.2 at day 60).

Misses and limitations:

- **The model is too optimistic about the depth of remission.** End-of-induction MRD <0.01 % in 91 % of paediatric patients against the 75–85 % reported; molecular response at day 85 on dasatinib + steroid 96.5 % against the 19 % complete molecular responses in GIMEMA LAL1509 (that endpoint is a BCR-ABL1 transcript assay roughly two logs more sensitive than the 10⁻⁴ threshold the model uses, so the two numbers are not strictly comparable — but the direction of the gap is real); MRD negativity among responders 27 % (TOWER 76 %), 58 % (INO-VATE 78 %) and 57 % (ELIANA 100 %). In the model the depth of response and the probability of response are both set by the size of the resistant subclone, so the two cannot be tuned independently; separating "refractory" from "antigen-low but clearable" disease would need a third clone.
- **CRS is under-predicted for blinatumomab** (5 % any grade against 14 %, no grade ≥3 against 5 %) **and over-predicted for CAR-T** (95 % any grade against 77 %). The grading is a threshold on a single IL-6-receptor signalling variable; a real CRS grade depends on fever, vasopressors and oxygen.
- **HD-MTX at the end of infusion is 52 µM**, at the low end of the 50–100 µM range, and **ponatinib's terminal half-life is 14 h** against ≈24 h.
- **Vincristine at 24 h is 0.6 ng/mL**, lower than the ≈1 ng/mL usually measured, so the model slightly understates the duration of exposure.
- **No ICANS, no veno-occlusive disease, no tumour-lysis syndrome, no infection model, no transplant**, although all four appear in the map as endpoints. There is no mortality model, so survival cannot be simulated.
- **De novo resistance is switched off** (`mu_res = 0`). With the parameter on, a mutation flux proportional to a burden of ~10¹² cells generates an escape clone of ≈10³ cells within days in every patient, which a deterministic ODE then treats as certain relapse; representing that honestly needs a stochastic model of the small-number regime.
- **Several parameters are assumptions**, marked `ASSUMED` in the file: all nine EC50/Emax pairs for cell kill, the CAR-T kill coefficient and ceiling, the IL-6 production constants and the crowding coefficient. They are calibrated to the trial endpoints above, not measured.
- **Scenarios model only the blocks they name.** Induction without consolidation or maintenance relapses in the model, as it does in reality; the scenarios are not complete protocols.
