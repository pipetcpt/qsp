# Atypical haemolytic uraemic syndrome QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.4.x + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (2026-06-27, labelled "18 compartments", never ran) → **v2** (26 ODE states, time in days; rebuilt from scratch) |
| Verdict | **FAIL → PASS (v2).** v1 did not parse, did not compile once patched, had no steady state and no drug pharmacokinetics at all — the three "drugs" other than eculizumab were on/off switches in `$MAIN`. v2 passes 40/45 checks: 12/12 fitted, 6/6 structural, 21/26 held out. Shiny: 63/63 renders under three input sets; 9 tabs viewed in Chromium with 0 output errors and 0 page errors. References: 49/49 PMIDs verified (v1: 14/55). |

---

## 1. What was checked, and what v1 did

| Area | Method | Result for v1 |
|------|--------|---------------|
| Code | Ran `ahus_mrgsolve_model.R` with `Rscript`, then patched it until it ran. | Three separate blocking faults. (a) The `@annotated` `$PARAM` block had a parameter description wrapped onto a second line, so the model did not parse. (b) 17 compartments were listed in `$CAPTURE` and the same symbols were also declared with `capture` in `$TABLE`, so the C++ build failed with "expected initializer before 'Cc_nM_out'". (c) Once those were patched the scenario runner crashed: `simulate_scenario()` passed a plain data frame with `evid = 0` rows to `ev()`. |
| ODEs | Ran the patched v1 over 365 days for every scenario. | There was no steady state in any regime. With no treatment and the regulators set to normal, C3 still fell from 8000 to 7149 nM over a year, haemoglobin rose from 7.5 to 76 g/dL, platelets rose from 60 to 4635 ×10⁹/L and GFR climbed to its cap of 90 — the "disease" state simply relaxed to an arbitrary set of ceilings. Platelet, haemoglobin and GFR production were constant zero-order terms with no feedback, so every state was unbounded in one direction and clamped in the other. |
| Units | Read the ODE block against the declared units. | Rate constants in h⁻¹ (`kC3syn`, `kC3deg`, `kAP`) were multiplied by 24 in some places and used raw in others on a time axis in days. The TMDD block used three different conversions for the same quantity: `dxdt_Drug_C` subtracted `kon·(Drug_C/V1)·C5free·V1`, `dxdt_Drug_C5` added the same product scaled by `148/1000`, and `dxdt_C5free` subtracted a third expression. Antibody and C5 were therefore not conserved in any consistent set of units. |
| Pharmacology | Read how each drug acted. | Only eculizumab had pharmacokinetics. Ravulizumab was the same antibody given on a different schedule with no change in clearance or half-life — the single property that defines the drug. Iptacopan was `if(scenario == 5) fB_inhibition = 0.95;` and danicopan `if(scenario == 4) fD_inhibition = 0.80;` — fixed multipliers switched on by a scenario integer, with no dose, no concentration and no exposure-response. There was no plasma exchange, no trigger, no relapse after stopping, no irreversible renal damage and no population. |
| Science | Compared v1 with the literature. | The GFR equation combined a loss term proportional to `Endo_inj/6.0` with a recovery term proportional to `(1 - Endo_inj/10)`, so a patient could gain filtration while being injured. Haptoglobin was consumed by a "proxy for free haemoglobin" that was the haemoglobin loss *rate*, not free haemoglobin. CH50 was driven only by free C5 and so fell to 5–7 % in untreated patients, which would mean every untreated patient looks fully anticoagulated on a CH50 assay. The initial conditions hard-coded one presenting patient, so the model could not represent a carrier in remission — that is, it had no way to express the incomplete penetrance that defines the disease. |
| Shiny | Opened the app. | It embedded a *second, different* copy of the model in its own string and required `shinydashboard`, `plotly` and `DT`. The two models disagreed; the app could not reproduce anything in the R script. |
| Map | Checked every arrowhead, every edge direction and consistency with the ODEs. | v1 did mark 24 edges as inhibitory, but 11 more that are inhibitory were drawn as activations — including every loss-of-function variant (`CFH_mut -> CFH_prot [label="LOF"]` as a plain dashed arrow), factor H's cofactor activity against surface C3b, and CFHR1 competing for the C3b binding site. Ten edges pointed the wrong way, drawing an effect as the cause of its own cause: `CH50_calc -> C5` ("measures activity"), `genetic_test -> CFH_mut`, `anti_CFH_test -> anti_CFH`, and the convertases pointed at their own substrates while the substrates were drawn as spontaneously becoming their own products. It also drew a whole classical/lectin-pathway cluster and four drugs (avacopan, pegcetacoplan, crovalimab, plasma infusion) that no version of the model contains. Redrawn — see §6. |
| References | `python3 ../scripts/validate_refs.py` on every PMID. | 41 of 55 PMIDs pointed at unrelated papers (PMID 16533862, cited as "Atypical haemolytic uraemic syndrome", is a paper on allopregnanolone and the forced swimming test). One entry — "Systems pharmacology model of complement alternative pathway dysregulation in aHUS" — carried no PMID and has no matching record in PubMed. |

---

## 2. What v2 is

26 ODE states, time in days. Every synthesis rate is derived in `$MAIN` from its own steady-state constraint, so the healthy fixed point is exact by construction rather than by tuning, and the disease is produced by changing regulator activity and applying a trigger.

| Module | Content | Source |
|---|---|---|
| Alternative pathway | C3 with tickover initiation and a saturating amplification loop; surface convertase C3b/Bb whose decay is proportional to regulator capacity (FH × FI × MCP). Regulation is lost as the cube of endothelial injury, so a carrier's quiescent state is robust while a full flare is self-sustaining. | Pangburn 2023; Harboe 2004; Zewde 2016 |
| Terminal pathway | C5 convertase assembly is a Hill function of convertase density (n = 3); C5 cleavage drives endothelial MAC, expressed in multiples of the healthy load, and soluble C5b-9. CH50 is a power function of free C5. | Noris 2014; Peffault de Latour 2015 |
| Anti-C5 antibody | Two compartments with full target-mediated disposition: association/dissociation with C5, **bivalent binding** (`STOICH = 2`), and elimination of the complex. Ravulizumab is the same structure with its own clearance *and* `FREC = 0.75`, the fraction of antibody recycled after pH-dependent release of C5 in the endosome — the engineered property that actually gives it an eight-week interval. | Thomas 1996; Lee 2019; Rondeau 2020 |
| Proximal inhibitors | Iptacopan (factor B) and danicopan (factor D) as oral drugs with gut and central compartments and Emax inhibition of convertase formation. Their exposure parameters are approximations and are labelled as assumptions. | Mainolfi 2020; Kulasekararaj 2021 |
| Plasma exchange | Each session adds exchanged factor H, which decays with the 6-day half-life of the protein; the effect on regulator capacity saturates at +0.30, so exchange controls milder episodes and fails in severe ones. | Noris 2010 |
| Endothelium and thrombosis | Injury rises with MAC above a sublytic threshold (Hill n = 2) and is repaired; microvascular thrombosis has its own steep threshold in injury (n = 4). The two thresholds together give the model genuine bistability — a regulator defect alone is not enough, a trigger is needed. | Noris 2009; Jokiranta 2017 |
| Haematology | Platelet consumption, red-cell fragmentation, free plasma haemoglobin, haptoglobin consumption, LDH release and clearance, schistocytes; transfusion support below 7 g/dL; erythropoietic compensation falls with nephron mass. | Dale 1972 |
| Kidney | Acute glomerular injury, conversion of sustained injury into irreversible scarring (driven by the fraction of *surviving* nephrons that are injured, so prolonged TMA keeps destroying what is left), eGFR from functioning nephron mass, serum creatinine by mass balance, and renal replacement below 10 mL/min. | Legendre 2013; Fakhouri 2016 |
| Trials | Virtual populations with variability in regulator activity, trigger size, pre-existing nephron loss, platelet consumption, renal recovery and scarring, plus a diagnostic delay before therapy and plasma exchange in 85 % of patients while they wait. Patients are screened on each trial's entry criteria at the day therapy starts. Endpoints use an observation model: assay variability and the requirement that normalisation be confirmed on two measurements four weeks apart. Death or withdrawal before week 26 counts as non-response. | Fakhouri 2016; Rondeau 2020; Greenbaum 2016 |

Ten reference scenarios are in `ahus_scenarios.csv`: healthy control, untreated flare, plasma exchange only, eculizumab on day 2, eculizumab delayed to day 14, paediatric eculizumab, ravulizumab, iptacopan monotherapy, eculizumab + danicopan, and eculizumab stopped at month 6.

---

## 3. Key results

- **Pharmacokinetics.** Eculizumab 1200 mg every two weeks gives a steady-state free-drug trough of 86 µg/mL with free C5 at 0.036 µg/mL and CH50 at 0.0001 % — against the clinical targets of >50 µg/mL free drug, <0.5 µg/mL free C5 and ≤10 % CH50. Total C5 accumulates 2.5-fold because the antibody retains C5 in the circulation, which is the observed behaviour. Ravulizumab 3300 mg every eight weeks gives a trough of 491 µg/mL against the label target of ≥175 µg/mL.
- **Untreated natural history.** After a trigger, a patient with 35 % factor-H activity reaches platelets 50 ×10⁹/L, LDH 11 × ULN, haptoglobin 0.05 g/L, schistocytes 4.1 %, sC5b-9 875 ng/mL, C3 1.05 g/L and eGFR 8 mL/min within two weeks, and reaches end-stage renal disease within a year. A carrier with the same defect and **no** trigger keeps platelets at 249 and eGFR at 94 for two years — the model reproduces incomplete penetrance rather than assuming the disease.
- **Trial emulation.** Fakhouri 2016: dialysis discontinued in 71 % of those starting on dialysis (observed 79 %); 6.5 % died or withdrew before week 26 (observed 4 deaths among 58 in Rondeau 2020, 3 of 41 not completing in Fakhouri 2016). Rondeau 2020: complete TMA response 65 % (observed 53.6 %), platelet normalisation 93 % (83.9 %), creatinine improved ≥25 % in 68 % (58.9 %). Greenbaum 2016 paediatric: haematologic normalisation 90 % (82 %), dialysis discontinued 73 % (82 %).
- **Timing.** Patients treated in the earlier half of the diagnostic-delay distribution end week 26 with an eGFR 5.4 mL/min/1.73 m² higher than those treated later, reproducing Legendre's finding that earlier intervention gives greater renal recovery. The mechanism in the model is explicit: the longer the acute injury persists, the more of it converts into scarring.
- **Plasma exchange** controls the episode over about three weeks and the disease rebounds once it stops — the clinical picture of plasma dependence.
- **Stopping the C5 inhibitor** causes relapse in 42 % of the virtual cohort, concentrated in patients with the severest regulator defect (relapse ratio 12 between the worst and the best 60 %).

---

## 4. Misses, and what each one means

| Check | Model | Observed | Interpretation |
|---|---|---|---|
| Fakhouri 2016 complete TMA response | 88 % | 73 % | Once C5 is blocked, every surviving patient in the model normalises platelets and LDH. The model has no competing cause of persistent cytopenia or raised LDH — no sepsis, no transplant, no malignant hypertension, no DGKE disease, no alternative diagnosis — so it cannot generate the real non-responders. Death and withdrawal (6.5 %) and assay variability are modelled and account for part of the gap, not all of it. |
| Rondeau 2020 LDH normalisation | 95 % | 77 % | Same cause. |
| Greenbaum 2016 paediatric complete TMA response | 89 % | 64 % | Same cause, and the paediatric emulation scales the antibody pharmacokinetics allometrically from the adult parameters rather than using a paediatric population model, which does not exist in the public literature for this drug in aHUS. |
| Legendre 2013 trial 1 mean platelet rise at week 26 | +175 | +73 ×10⁹/L | A difference in the baseline, not in the response. Trial 1 enrolled patients whose platelets were falling despite plasma exchange, with a mean baseline near 110 ×10⁹/L; the emulated cohort enters at a mean of about 50, so the same end point produces a much larger rise. The week-26 platelet counts themselves agree. |
| Relapse after stopping | 42 % | 22–23 % | The model's quiescent branch is stable only above about 45 % regulator activity; below that, withdrawing the antibody returns the patient to the TMA attractor even with no new trigger. The real cohorts were also selected — patients were chosen for discontinuation on clinical and genetic grounds — which the emulation does not reproduce. The *direction* is right: relapse concentrates in the severest defects, as Fakhouri 2021 reported. |

Other limits, stated rather than fitted: iptacopan and danicopan exposures are assumptions, since no population pharmacokinetic model for either drug in aHUS is public; extrarenal involvement (CNS, cardiac, gastrointestinal) is drawn on the map but not modelled; anti-factor-H antibody titres are represented only through their effect on factor-H activity; kidney transplantation and recurrence in the graft are not modelled; and the trigger is a single lumped quantity rather than a specific infection or pregnancy.

---

## 5. Checks

All 45 checks with their values, ranges and sources are in [`ahus_calibration.csv`](ahus_calibration.csv); the full run, including the ten reference scenarios, is in [`ahus_validation_output.txt`](ahus_validation_output.txt). Reproduce with:

```bash
Rscript ahus_mrgsolve_model.R
```

Summary: **40/45 pass** — 12/12 fitted, 6/6 structural, 21/26 held out.

---

## 6. Map and app

- **Map.** `ahus_qsp_model.dot` was redrawn to match v2 (212 nodes, 14 clusters, 322 edges of which 70 are inhibitory) and rendered to SVG and 150 dpi PNG with `dot`. One cluster holds all 26 ODE states plus the 13 algebraic intermediates of `$ODE`, with every edge labelled as a term of a `dxdt_*` equation. v1's drug and regulator blocks were already drawn with `arrowhead=tee` — 24 of them — so the errors were elsewhere: 11 further inhibitory relationships drawn as activations (every loss-of-function variant, factor H's cofactor activity, CFHR1 competition, consumption of platelets, red cells and haptoglobin, nephron loss), 10 edges pointing from effect back to cause, and whole clusters of biology and four drugs that the model does not contain. Crimson is now reserved exclusively for inhibitory edges, so colour and arrowhead can never disagree.
- **App.** `ahus_shiny_app.R` was rewritten to `source()` the model file instead of carrying its own copy, and to use base shiny and ggplot2 only. Nine tabs: patient profile, drug PK, complement PD, haematology, kidney, clinical endpoints, biomarkers, regimen comparison and the calibration table. Verified with `shiny::testServer` under three input sets (63/63 outputs rendered, 0 errors) and then opened in headless Chromium, where all nine tabs rendered 16 plots with no output errors and no page errors.

---

## 7. Honest summary

v1 was not a model: it never ran, and when forced to run it had no steady state, inconsistent units, and three of its five "treatments" were integer switches. v2 runs, has an exact healthy fixed point, conserves creatinine mass, reproduces the pharmacokinetics and pharmacodynamics of both licensed anti-C5 antibodies, and reproduces the renal endpoints of four single-arm trials. Its systematic weakness is the opposite of v1's: it is too optimistic about haematological response, because every patient in it has complement-mediated disease and nothing else.
