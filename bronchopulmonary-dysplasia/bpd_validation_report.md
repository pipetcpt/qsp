# Bronchopulmonary Dysplasia QSP model — validation report
# 기관지폐이형성증 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run); shiny `testServer` and headless Chromium (Playwright); Graphviz; PubMed E-utilities |
| Model version | v1 (37 "ODE compartments", never parsed or compiled) → **v2.0**: 34 ODE states in days, rebuilt, plus a virtual-trial layer |
| Verdict | **FAIL → PASS (v2), with recorded misses.** **44/54 checks** pass: structural 6/6, PK 7/7, fitted 9/9, held-out 16/26, falsifier 6/6. References: **133/133** verified (v1's 127 were all correct, and 6 sources were added). Shiny: **78/78** outputs render under 6 input sets, and all 8 tabs open in Chromium with 0 output errors and 0 page errors. Map: inhibition semantics fixed, v2 cluster added, re-rendered (235 nodes, 17 clusters). |

To reproduce (from `bronchopulmonary-dysplasia/`):

1. **Fit:** `Rscript bpd_fit.R > bpd_fit_output.txt` (about 10 min). It writes `bpd_fit.csv`, which the model reads.
2. **Validation:** `Rscript bpd_validation.R > bpd_validation_output.txt` (about 3 min). It writes `bpd_calibration.csv`.
3. **Shiny:** run `Rscript bpd_shiny_test.R`, then `shiny::runApp("bpd_shiny_app.R")`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | `mcode()` failed at parse: four `@annotated` parameter descriptions ran onto a second line ("improper annotation format"). With that patched, the C++ build failed: `double d` and `double dwin` were each declared twice in `$ODE`, and mrgsolve hoists them to one scope. **No number in v1's README came from the R model.** They came from a Python re-implementation, `bpd_reference_impl.py`, of the same (defective) equations. |
| Birth weight | The default `exp(0.2718·GA − 6.35)` gives 3.5 kg at 28 weeks and **18 kg at 34 weeks**. v1's own virtual population used this default (`BW = 0`), so its infants weighed 3–47 kg. |
| Baseline | A healthy, uninjured infant did not follow the model's own "ideal" trajectory, because the gate was below 1 at baseline (retinol, VEGF, IGF). A 28-week infant without chorioamnionitis reached only 84 % of the ideal alveolar surface at 36 weeks. FiO2 was 0.30 at birth in every infant, so every infant was "grade 1" from birth. |
| Mortality | PVR used absolute capillary density against the 36-week lung. Every preterm infant therefore had a "PVR" of 5–12 by construction. A healthy 28-week infant had **16.5 %** modelled mortality and the reference 25-weeker 45 % by 36 weeks. With the low SpO2 band, survival fell from 0.60 to 0.35, against SUPPORT's death RR of 1.27. |
| Endpoints | Any BPD was **100 %** in v1's own virtual population (its code comment admits it). O2 days equalled the full 77 days in all but one scenario. |
| Scenarios | S10 compared azithromycin in a Ureaplasma-positive infant against a Ureaplasma-negative control, so the drug looked null. Sildenafil from day 28 raised 36-week alveolar surface, an effect with no clinical support. PDA closure reduced BPD, which BeNeDuctus and Baby-OSCAR refute. Vitamin A raised plasma retinol to 3–3.6 µmol/L, about 4× the Tyson range. |
| Units | Doses and states were continuous rate windows rather than doses. The dexamethasone t½ was 4.6 h (Lugo 1996: 8.6 h below 27 weeks), and the hydrocortisone input gave a cortisol level of ~70 µg/dL at "low dose". |
| References | **127/127 PMIDs correct** (titles and years match PubMed); this was v1's strongest part. |
| Map | 82 inhibitory edges, labelled "-", were drawn with ordinary arrowheads. The azithromycin anti-inflammatory arm and the effect of PDA duration were drawn as established. |
| Shiny | It sourced the model, which did not parse, so the app could not start. |

## 2. v2 design · v2 설계

The time unit is the day. PK amounts are per kg, so label mg/kg doses are entered as events. Disease states are relative: 0 or 1 is the healthy infant. Every parameter in `bpd_mrgsolve_model.R` is tagged `[LIT]`, `[FIT Cn]` or `[ASSUMED]`.

1. **Developmental programme (kept from v1, corrected).** `ALV_ideal(PMA)` is closed-form. G = 1 in a healthy, vitamin-A-replete infant, so the uninjured infant follows the ideal to within 0.01 % (check S1). The capillary bed has its own gate. `LOSTW` is the lost window.
2. **Injury and inflammation.** Ventilator injury `KVILI·SUP^1.5·[MV·(1 − EFF_VTV·VTV) + 0.08·(1 − MV)]`. Hyperoxia buffered by antioxidants that mature with PMA. Chorioamnionitis (decays with τ = 7 d), Ureaplasma and sepsis. These feed a saturating inflammation state, which drives neutrophils/proteases, TGF-β (half mechanical) and oxidants.
3. **Respiratory-need loop.** RN combines immaturity(PMA), RDS (set by GA, antenatal steroids and surfactant; resolves at 0.35/d), alveolar–capillary deficit, fibrosis, lung water and inflammation. It is multiplied by (1 − GR compliance effect).
   - Support follows RN with a lag of 0.5 d.
   - Invasive ventilation starts above THMV and stops only below THMV − 0.3 (ventilator dependence). Apnoea of prematurity adds to the drive, and caffeine reduces it.
   - FiO2 rises above the room-air reserve RES.
   - The same quantity gives BPD at 36 weeks (`logistic((SUP − RES)/0.10)`) and moderate/severe BPD (FiO2 ≥ 0.30).
4. **PK.** Caffeine (Lee 1997 CL, Charles 2008 V); dexamethasone (Lugo 1996); hydrocortisone (assumed: 1 mg/kg/d adds ~17 µg/dL); budesonide, intratracheal or inhaled with 10 % deposition, in a lung and a systemic compartment; vitamin A (IM depot → body pool → plasma retinol limited by RBP, with between-infant RBP variation); azithromycin (Merchan 2015, 2-compartment). Steroids share one dexamethasone-equivalent GR occupancy (EC50 ≈ 10 nM). Lung occupancy drives transrepression and compliance. Systemic occupancy drives the antiproliferative gate cost, IGF-1 suppression and weight.
5. **Mortality.** An immaturity hazard (GA-dependent, decaying over the first weeks), plus respiratory failure, hypoxaemia, PH and sepsis.
6. **Virtual trials** (`bpd_trials.R`). Each trial has its own population:
   - GA distribution and birth-weight cap;
   - chorioamnionitis 40 %, antenatal steroids 85 %, Ureaplasma 35 %, PDA 45 %;
   - log-normal susceptibility, apnoea, frailty and RBP effects.

   Arms run on the same infants. Endpoints are expectations (death, BPD among survivors, death or BPD, survival without BPD, moderate/severe BPD). Trials of ventilator-dependent infants enrol by the control-arm state on the enrolment day. Usual care after 2006 includes caffeine.

### Fitted parameters (`bpd_fit.R`; training population seed 11, n = 150 per target)

| Tag | Parameter | Target | Value |
|-----|-----------|--------|-------|
| C1 | H0, immaturity hazard | survival 65 % at 24 weeks (Stoll 2015) | 0.0507 /d |
| C2 | BGA, decline per week of GA | survival 94 % at 28 weeks (Bell 2022) | 0.454 |
| C3 | RES, room-air reserve (BPD threshold) | BPD 55 % at 26 weeks (Stoll 2015) | 0.362 |
| C9 | KFIO, FiO2 steepness | moderate/severe BPD 59.3 %, Baby-OSCAR placebo | 2.26 |
| C4 | CAF_EMAX | CAP OR 0.63 | 0.831 |
| C5 | EFF_VTV | VTV death or BPD RR 0.73 | 0.717 |
| C6 | GR_ECOMP | PREMILOC OR 1.48 | 0.896 (**at the 0.9 bound**) |
| C7 | HHX, direct hypoxaemia hazard | SUPPORT death RR 1.27 | 1.0e-5 (**at the lower bound**; model gives 1.33–1.38) |
| C8 | WR, retinoate gate weight | Tyson RR 0.89 | 1.32 |

Two parameters are at bounds:

- **PREMILOC (C6).** Its benefit can be reached only with a near-maximal GR compliance effect. As a result, lung-local steroids act very strongly in single infants: on the 25-week reference infant, inhaled budesonide cuts ventilator days from 56 to 3. The population NEUROSIS RR (0.69 vs 0.74) still passes.
- **SUPPORT (C7).** The direct hypoxaemia hazard went to zero, because the low-SpO2 arm's excess deaths already arise through the hypoxaemia → vascular remodelling → PH path. They overshoot (1.33–1.38 vs 1.27), and NeOProM (1.17) is a recorded miss.

### Development history: disclosure

The first fit (before `HYS`) drove caffeine Emax, VTV efficacy and GR compliance to their bounds. Early exposure had too little leverage because the septation drive peaks at 32 weeks. Ventilator dependence (`HYS`) was then added, the VILI and hyperoxia weights were rebalanced, and the model was refitted.

A preliminary validation on unfitted defaults was then run. It exposed five structural defects, which were fixed **before** the final fit:

1. the steroid antiproliferative effect was driven by lung occupancy, which made inhaled budesonide raise BPD;
2. PDA injury gave closure a benefit that the trials refute (`KPDA` set to 0);
3. retinol had no between-infant variation;
4. positive-pressure duration ignored apnoea;
5. a 0/0 NaN occurred when caffeine Emax was 0.

Checks H3, H4, H6 and H24/H25 were therefore seen once before the final fit and are not fully blind. No parameter was changed after the final validation run.

## 3. Results · 결과 (`bpd_calibration.csv`)

| Group | Model vs observed |
|-------|-------------------|
| Structural 6/6 | Uninjured replete infant: max deviation from ALV_ideal 0.0097 %, gate drift 1e-4. 18 scenarios × 3 extreme infants (GA 23–31): 0 non-finite values, minimum state −1.4e-8. DART dexamethasone eliminated 0.89 mg/kg (dose 0.89). Death 44 → 5 % and BPD 81 → 32 % fall monotonically from 23.5 to 28.5 weeks. |
| PK 7/7 | Caffeine t½ on day 7 112 h (Charles 2008 mean 101); trough 15.3 mg/L on 5 mg/kg/d citrate. Dexamethasone t½ 8.6 h (8.6). Azithromycin Cmax 1.1 mg/L; Ureaplasma cleared by day 11. Retinol < 0.70 µmol/L: 51 % control (54 %), 26 % vitamin A (25 %). |
| Fitted 9/9, independent population | survival at 24 weeks 0.67 (0.65), at 28 weeks 0.946 (0.94); BPD at 26 weeks 0.57 (0.55); CAP OR 0.68 (0.63); VTV RR 0.71 (0.73); PREMILOC OR 1.48 (1.48); SUPPORT RR 1.38 (1.27); Tyson RR 0.89 (0.89); Baby-OSCAR moderate/severe 0.58 (0.59) |
| Held-out, natural history 1/2 | survival at 23 weeks 0.55 (Bell 2022, actively treated: 0.558); **Stoll 2010 BPD 0.62 (0.42, 2003–07): miss** |
| Held-out, caffeine 2/3 | CAP weight −23 g at 2 weeks (−23); death RR 0.98 (n.s.); **positive pressure stopped 2.0 weeks earlier (1.0): miss** |
| Held-out, budesonide 2/4 | NEUROSIS BPD RR 0.69 (0.74, CI 0.60–0.91); PLUSS survival free of BPD +3.7 pp (+2.7, CI −2.1 to 7.4); **NEUROSIS death RR 0.86 (1.24): miss**; **Yeh 2016 RR 0.92 (0.58): miss** (Yeh and PLUSS conflict with each other) |
| Held-out, systemic steroids 8/9 | DART O2 at 36 weeks −6.3 pp (−6); early dexamethasone BPD RR 0.82 (0.72, CI 0.63–0.82) and death or BPD 0.85 (0.88); early hydrocortisone BPD RR 0.84 (0.92) and death 0.92 (0.80); Watterberg 2022 RR 1.43 (1.27, CI 0.93–1.74); SToP-BPD OR 0.61 (0.87) and death OR 0.85 (0.59); **DART extubation gain +86 pp (+48): miss** |
| Held-out, ventilation strategy 0/2 | **LISA death or BPD RR 0.87 (0.59) and BPD RR 0.84 (0.57): miss** |
| Held-out, oxygen targets 0/1 | **NeOProM death RR 1.38 (1.17): miss** |
| Held-out, Ureaplasma 2/2 | AZTEC survival without moderate/severe BPD OR 1.28 (0.84, CI 0.55–1.29; null); Ballard Ureaplasma subgroup −20 pp (−21) |
| Held-out, PDA 0/2 | **Baby-OSCAR RR 0.95 (1.09): miss; BeNeDuctus +3.9 pp (−17.6): miss** |
| Held-out, iNO 1/1 | NO CLD +3.1 pp (+7.1) |
| Falsifiers 6/6 | furosemide lowers FiO2 on day 28 but leaves the 36-week BPD RR at 0.99; caffeine Emax 0, GR effects 0 and retinoate weight 0 each give an RR/OR of 1.000; an anti-inflammatory course started on day 1 gives +5.9 % more alveolar surface than the same course from day 21 |

### Misses (10/54), recorded rather than tuned away

1. **Stoll 2010 era (H2).** BPD is calibrated to the 2012 NICHD rate at 26 weeks (55 %). The 2003–07 cohort's 42 % reflects a different era and a different GA mix (it includes 22-week infants). The model has no secular trend.
2. **LISA (H19–H20).** Avoiding delivery-room intubation shortens ventilation, but the infant still needs support for apnoea and immaturity. The model's RR is 0.84–0.87, against the Cochrane 0.57–0.59, which comes from small, unblinded trials with heterogeneous comparators (mostly INSURE).
3. **DART extubation (H10).** The fitted compliance Emax (0.9, at bound, set by PREMILOC) gives dexamethasone an almost all-or-none extubation effect: 100 % vs 14 %, against 60 % vs 12 %.
4. **CAP positive pressure (H3).** Caffeine shortens it by 2 weeks rather than 1, because apnoea is weighted equally in the ventilation and positive-pressure drives.
5. **NEUROSIS mortality (H7) and Yeh 2016 (H8).** The model has no mechanism for the higher death rate with budesonide. Yeh's RR 0.58 and PLUSS's null cannot both be reproduced; the model sides with PLUSS, the larger and later trial.
6. **NeOProM (H21).** The low-SpO2 death excess is carried entirely by the PH path and overshoots.
7. **PDA (H24–H25).** With PDA injury set to 0, the PDA still adds lung water, so early closure helps slightly. The trials suggest that early ibuprofen is neutral or harmful, which the model has no mechanism for.

## 4. Shiny app · 앱

`bpd_shiny_app.R` sources `bpd_mrgsolve_model.R` and `bpd_trials.R`, so it has no second copy of the equations. Its 8 tabs:

1. patient profile and developmental window;
2. PK (6 drugs);
3. PD (lung programme);
4. clinical endpoints, against the usual-care comparator;
5. scenario comparison (18);
6. biomarkers (gate factors, PVR, Ureaplasma, weight);
7. virtual trial (5 calibration trials, any n and seed);
8. calibration table.

`bpd_shiny_test.R` rendered 78/78 outputs under 6 input sets. In headless Chromium all 8 tabs opened with 0 `.shiny-output-error` and 0 page errors (the app was started with `LANG=C.UTF-8`).

## 5. Map · 지도

- The 82 edges labelled as inhibitory now use `arrowhead=tee`. This includes G → LOSTW, LOSTW → ALV and antenatal G suppression.
- The azithromycin anti-inflammatory arm is dashed and annotated "not supported by AZTEC". The PDA-duration edge is dashed and annotated "closure trials null".
- A new cluster 17 shows the v2 respiratory-need loop (RN → SUP → MV with hysteresis → VILI; apnoea; BPD read-out; hazard; virtual trials).
- Re-rendered to SVG and to PNG at 150 dpi: 235 nodes, 17 clusters, 403 edges.

## 6. References · 참고문헌

All 127 v1 PMIDs were re-fetched from E-utilities: titles 127/127 and years 127/127 match. Six sources were added: AZTEC, Baby-OSCAR, PLUSS, BeNeDuctus, Lugo 1996 (dexamethasone PK) and Merchan 2015 (azithromycin PK). Result: 133/133 verified.

## 7. Limitations · 한계

- Many PD gains are `[ASSUMED]`. The 9 fitted parameters are identified only by the treatment contrasts and natural-history points listed above.
- The model omits several outcomes: ROP, NEC, IVH and neurodevelopment. `DEXEQ` (cumulative dexamethasone-equivalent exposure) is reported, but it is not converted into a cerebral-palsy risk.
- Mortality is mostly an immaturity hazard. Treatment effects on death come only through the respiratory, hypoxaemia, PH and sepsis terms.
- The ventilation decision is deterministic per infant. Its between-infant spread comes only from the random effects.
