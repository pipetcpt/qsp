# Androgenetic Alopecia QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.x + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (50 ODE states, days) → **v2.0** (same 50 states; repaired, refitted, validation suite added) |
| Verdict | **FAIL → PASS (v2), with documented misses.** v1 did not compile. Once patched, `$MAIN` overwrote `init()`, so every treatment arm restarted from an intact scalp with the burnt-in miniaturised follicles added on top (1683 hairs in a 1268-follicle area). Run correctly, finasteride gave +59 hairs vs placebo at 1 y, not the +101 in the header (Kaufman 1998: +107). v2 passes 44/51 checks (fitted 17/18, held-out 22/28, structural 5/5). Shiny: 54/54 outputs render under 3 input sets; all 11 tabs viewed in Chromium. References: 78/78 PMIDs verified (v1: 73/73 titles correct, but two calibration values were misquoted). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source()` the shipped `.R` file, then patch until it runs. | `mcode()` failed: three comma-separated declarations in `$ODE` (`double TAe1 = …, TAe2 = …`) are not lifted by mrgsolve, so `TAe2`, `pu3`, `f2`, … were undeclared. `burn_in()` called `cmt()`, which does not exist in mrgsolve. |
| Initial state | Ran the patched v1 arms from the burn-in state. | `$MAIN` set `A1_0`, `C1_0`, `T1_0` and the enzyme/hormone initial values on every call, which overrides `init()`. Each arm restarted with 1268 terminal follicles **plus** the burnt-in intermediate, vellus and lost follicles: TAHC 1683 at t = 0 in a 1268-follicle area. Every v1 scenario in R was therefore wrong. |
| ODEs | Read every equation; checked units, conservation and steady state. | The structure is sound. With no androgen drive, the intact scalp is an exact fixed point (drift 7 × 10⁻¹³ hairs over 10 y), follicles are conserved, the telogen fraction is 8.95 % and the shed 89.5 hairs/day. Problems were in parameters and in caps: the restitution probability hit its cap (0.9 − p_down) under every 5ARI, so 0.2, 1 and 5 mg finasteride and dutasteride gave almost the same benefit. |
| Calibration claims | Re-ran v1 (patched, with `init()` honoured) against the header's numbers. | Finasteride vs placebo +59 / +90 at 1 / 2 y (header +101.3 / +139.2; Kaufman +107 / +138). Dutasteride − finasteride at 24 wk +7. The reference patient presented at 45.2 y, but Kaufman enrolled men aged 18-41. The header said its numbers came from a Python twin. |
| PK | Simulated each drug input. | Finasteride, dutasteride and minoxidil PK matched labels. Spironolactone gave average canrenone 790 ng/mL at 100 mg/d (Gardiner 1989: 90). Topical finasteride was dosed at 2.5 mg twice daily (5 mg/d); the marketed 0.25 % spray delivers ~0.45 mg once daily. |
| Literature values | Fetched the abstracts of every calibration source. | Two values were misquoted. Piraccini 2022 reports serum DHT −34.5 % (topical) vs −55.6 % (oral); v1 cited "~−25 %". Drake 1999 reports a 13.0 % fall in scalp DHT on placebo; v1 compared raw drug-arm values to a model with no placebo effect, so the "fit" at 0.01 mg (−18 vs −15 %) was really −18 vs −2 %. |
| Shiny | All 18 outputs forced under 3 input sets in `testServer`; app launched and every tab opened in Chromium. | v1 embedded the broken model and read `mod@cmtn` (no such slot), so the patient table failed. The dose-response table was hard-coded text, not model output. v2: 54/54 renders, 0 output errors, 11 tabs. |
| Map | Checked direction, inhibition semantics and consistency with the v2 ODEs. | SRD5A2 → PSA and SRD5A2 → prostate volume were drawn as inhibition; 5AR activity raises both. All 20 "−" edges were ordinary arrows; they are now tee arrows, plus 8 more (28 in total). `ROS->P16->DPCN [label="−"]` put the minus on ROS → p16 as well. Labels disagreed with the ODEs: shed 100 000 × 0.10 (model 0.090), topical systemic F 0.6 % (model 0.2 %), and minoxidil restitution "× (1 + 0.60·mx)" (the model adds a separate term). New edges: hepatic minoxidil sulfation and the skin 5AR contribution to serum DHT. Re-rendered: 162 nodes, 17 clusters, 0 Graphviz warnings. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 73/73 titles matched. 5 calibration sources were added (D'Amico 2007, Gardiner 1989, Olsen 2006, Lucky 2004, the 5-year finasteride report): 78/78 verified. The calibration table was rewritten with v2 values. |

## 2. Defects found in v1

1. **Not runnable.** Comma-separated declarations in `$ODE` and a non-existent `cmt()` call.
2. **Initial conditions overrode the presenting patient.** Every treatment arm started from an impossible state.
3. **Unreproducible numbers.** The header, the README and the Shiny dose-response table quoted values from a Python implementation that the R model did not reproduce.
4. **Restitution saturated at its cap.** Dose-response and drug differences were flattened by the cap, not by the pharmacology the README described.
5. **Reference patient outside the trial population.** Presenting age 45-48 y vs 18-41 y in Kaufman 1998.
6. **Dosing errors.** Topical finasteride was ~10× the marketed daily dose, and canrenone exposure was ~9× too high.
7. **Misquoted calibration data.** Piraccini serum DHT, and the Drake placebo correction.
8. **Minoxidil responder split had little effect.** Follicular washout competes with sulfation, so SULT 2.0 vs 0.25 changed minoxidil sulfate only 2.75-fold.
9. **Map sign errors**, and labels inconsistent with the ODEs.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Code | Separate declarations; initial values set in R by `aga_intact()`; compartment names from `init()`. | — |
| Reference patient | GS 1.1. Untreated from an intact 18-year-old scalp to TAHC 876 at **35.5 y** (132 vellus follicles, 260 lost). | Kaufman 1998 |
| Follicle kinetics | Refitted with bounds: PUMAX 1.196, PDMAX 0.138, PAGE 0.052, PLOSS 0.100, TA4 66 d, PUW4A 0.90. Targets: Kaufman 1- and 2-y differences, Price 2006 192-wk placebo and finasteride changes, Gupta 2022 dutasteride − finasteride, and presenting age. An unconstrained fit drove vellus anagen to 2.7 d and p_age to 0, so bounds were imposed. | 9777765, 16781295, 35107565 |
| Serum DHT | 40.5 % of circulating DHT comes from the skin 5AR pool (W_SKIN, fitted). Without it, topical finasteride with >100× lower plasma levels could not lower serum DHT by 62 % of the oral effect. | Piraccini 2022 |
| Topical finasteride | 0.455 mg once daily, systemic fraction 1.1 % (Cmax ratio 0.008); scalp delivery FIN_SCL fitted so the 24-wk hair benefit equals oral. | Piraccini 2022 |
| Minoxidil | Non-responder SULT 0.05 (was 0.25); population = 40 % responders. Hepatic sulfation of systemic minoxidil (MX_HEP), so oral minoxidil works in topical non-responders. PUMX 3.96, EC50 4.09, Hill 4.96, MX_HEP 0.666 fitted to Olsen 2002 (5 % vs 2 %), Gupta 2022 (finasteride − 2 %, oral 5 mg ≈ finasteride) and a non-responder/responder ratio of ~0.15. | 12196747, 35107565, 25112173 |
| Spironolactone | Canrenone V/F 780 L (Cavg,ss 91.6 ng/mL). | Gardiner 1989 |
| Female arm | GS 0.20, ARIND 0.75: presents at 52 y; finasteride +6 vs placebo (Price 2000: null); minoxidil +27 at 48 wk. | 11050579, 15034503 |
| Finasteride absorption | KA 40/d (Cmax,ss 7.5 ng/mL; label ~9). | label |
| Driver | `aga_scenarios()` (19 arms + severity ladder), `aga_validate()` (51 checks), `main_aga()`. | — |

## 4. Key v2 results

- **Finasteride.** vs placebo +95 at 1 y and +147 at 2 y (Kaufman: +107, +138). At 192 weeks the placebo arm has lost 15.7 % of its count and the finasteride arm gained 9.1 % (Price 2006: −13.0 %, +7.2 %). The net hair-weight effect is 2.56× the net count effect (2.27). The 48-week net count gain is +10.2 % (Van Neste 2000: +8.3 %, held out). Serum DHT at 0.05, 0.2, 1 and 5 mg: −47.5, −63.4, −70.6, −75.0 % (Drake: −49.5, −68.6, −71.4, −72.2). The 0.2 mg benefit is 0.87 of 1 mg and 0.01 mg is 0.04 (Roberts 1999: inferior; ≈ placebo). PSA ×0.57 at 48 wk (D'Amico 2007: −40 to −50 %). Testosterone +13 %.
- **Dutasteride.** Serum DHT −97.6 % (Clark 2004: −94.7 %); +123 vs placebo at 1 y.
- **Topical finasteride.** Same scalp DHT and hair benefit as oral, serum DHT −44 % vs −71 %, PSA ×0.89.
- **Minoxidil.** The 5 % population mean is +62 at 1 y (responders +115, non-responders +28). The 5 %/2 % ratio is 1.36. Responders shed up to 2.0× placebo in the first 8 weeks (the "dread shed"). Oral 5 mg is +85 at 1 y with MAP −3.6 mmHg. Topical MAP −1.0 mmHg.
- **Withdrawal and timing.** Stopping finasteride at 2 y leaves +192 at 5 y (continuous: +266). Starting 2 y late gives +189 at 5 y. Taking 4 of 7 doses gives +78 at 1 y (83 % of the benefit).
- **Setipiprant.** Full CRTH2 blockade predicts +18 at 1 y with PGD_EFF 0.18. The phase 2a trial was negative, so the PGD2 arm is probably weaker than this (as v1 also noted).

## 5. Remaining misses and limits

- **Dutasteride scalp DHT** −92 % vs −51 to −79 % (held out; known in v1). A larger 5AR-independent scalp floor would fix it but would weaken finasteride 1 mg.
- **Drake 0.01 and 0.05 mg scalp DHT** (placebo-corrected −2 and −56 %; model −18 and −43 %). Mass-action capture cannot produce such a steep step between 0.01 and 0.05 mg, and the 0.05 mg scalp value is non-monotonic in the source.
- **Terminal:vellus ratio 6.7** vs 1.7 in Whiting 1993 biopsies, and **non-anagen 29.6 %** vs 38-40 % by phototrichogram. The model's vellus pool is small. Whiting's biopsies were diagnostic, from more advanced vertices, and phototrichograms count slow-growing hairs as non-anagen.
- **Dutasteride − finasteride at 24 wk** +25 vs 36 (CI 26-47), and **net hair weight** +63 % vs +46 %.
- **Shape of the finasteride response.** The model under-predicts year 1 (95 vs 107) and over-predicts year 2 (147 vs 138); the trial response plateaus sooner.
- **Oral minoxidil 1 mg** has almost no effect, because the fitted Emax is steep (Hill 4.96). Clinical low-dose oral minoxidil does work, so the model under-predicts it.
- **Identifiability.** W_SKIN (0.405) and FIN_SCL are identified only by one topical trial. The minoxidil non-responder ratio of 0.15 is an assumption built on Goren 2015's "~40 % regrow".
- "Full text as remembered" values (Olsen 2002: 14.7 hairs/cm² over placebo, used only as a held-out range) should be checked against the PDF.
- **Not modelled:** frontal vs vertex regions, inflammation and fibrosis dynamics (map only), PRP, low-level laser, microneedling, JAK inhibitors, latanoprost, transplantation.

## 6. Files

| File | Content |
|---|---|
| `aga_mrgsolve_model.R` | v2 model, scenarios, validation suite (`main_aga()`) |
| `aga_calibration.csv` | 51 checks with observed value, model value, tolerance, PMID and kind |
| `aga_validation_output.txt` | Console output of `main_aga()`, including the scenario table |
| `aga_shiny_app.R` | 11-tab dashboard sourcing the model |
| `aga_qsp_model.dot/.svg/.png` | Mechanistic map v2.0 |
| `aga_references.md` | 78 verified references and the v2 calibration table |
