# 기관지폐이형성증 (Bronchopulmonary Dysplasia, BPD) — QSP 모델 v2.0

> **v2.0 (2026-12-13, scheduled validation).** v1 never parsed or compiled. Once patched, it gave a 34-week infant a default birth weight of 18 kg and a healthy 28-week infant 16 % mortality, and any-BPD was 100 % in its own virtual population. v2 keeps v1's central idea, alveolarisation as a developmental programme whose window closes, and rebuilds the model around one respiratory-need loop, neonatal PK and a virtual-trial layer. Full report: [`bpd_validation_report.md`](bpd_validation_report.md).

## 산출물 · Deliverables

| File | Content |
|------|---------|
| [`bpd_qsp_model.dot`](bpd_qsp_model.dot) · [SVG](bpd_qsp_model.svg) · [PNG](bpd_qsp_model.png) | Mechanistic map: 235 nodes, 17 clusters, 403 edges (82 inhibition edges with tee heads; new v2 cluster) |
| [`bpd_mrgsolve_model.R`](bpd_mrgsolve_model.R) | mrgsolve model: 34 ODE states in days, 18 scenarios, virtual population and trial helpers |
| [`bpd_trials.R`](bpd_trials.R) | Trial populations and the 9 calibration targets |
| [`bpd_fit.R`](bpd_fit.R) → [`bpd_fit.csv`](bpd_fit.csv), [`bpd_fit_output.txt`](bpd_fit_output.txt) | Fit of 9 parameters to 9 published numbers (training population, seed 11) |
| [`bpd_validation.R`](bpd_validation.R) → [`bpd_calibration.csv`](bpd_calibration.csv), [`bpd_validation_output.txt`](bpd_validation_output.txt) | 54 checks on an independent population (seed 2026) |
| [`bpd_shiny_app.R`](bpd_shiny_app.R), [`bpd_shiny_test.R`](bpd_shiny_test.R) | 8-tab Shiny app that sources the model; testServer script |
| [`bpd_references.md`](bpd_references.md) | 133 PubMed references, all verified |

## 모델 구조 · Model structure (v2)

Time is the day of postnatal life, and PMA = GA + t/7.

- **Developmental programme.** The septation drive S_dev(PMA) is a two-sided Gaussian peaking at 32 weeks. Its integral is closed-form, so the surface of an uninjured infant, `ALV_ideal(PMA)`, is exact. A growth gate `G = VEGF^0.35 · IGF^0.25 · RA^WR · NO^0.15 / (1 + 1.5·TGF) · (1 − 0.25·GR_systemic)` equals 1 in a healthy, vitamin-A-replete infant, who therefore follows the ideal exactly. `LOSTW` counts the surface that was scheduled but not built.
- **Injury → inflammation.** Ventilator injury (SUP^1.5, reduced by volume targeting), hyperoxia buffered by maturing antioxidants, chorioamnionitis, Ureaplasma and sepsis drive a saturating inflammation state. That state drives neutrophils/proteases, TGF-β (with a mechanical share) and oxidants, which close the gate and build septal fibrosis.
- **Respiratory-need loop.** `RN = immaturity(PMA) + RDS + alveolar–capillary deficit + fibrosis + lung water + inflammation`, multiplied by (1 − GR compliance effect). Support follows RN. Invasive ventilation is intubated above a threshold and extubated only below a lower one (ventilator dependence); apnoea of prematurity adds to the drive, and caffeine reduces it. FiO2 rises above the room-air reserve RES. BPD at 36 weeks is `logistic((SUP − RES)/0.10)`; moderate/severe BPD uses the FiO2 ≥ 0.30 threshold.
- **PK per kg.**
  - caffeine: Lee 1997 clearance, Charles 2008 volume;
  - dexamethasone: Lugo 1996, GA-dependent;
  - hydrocortisone;
  - budesonide: intratracheal and inhaled, lung and systemic;
  - vitamin A: IM depot → body pool → plasma retinol limited by RBP;
  - azithromycin: 2-compartment, Merchan 2015.
- **Mortality.** Immaturity hazard (GA-dependent, early), plus respiratory failure, hypoxaemia, pulmonary hypertension and sepsis.
- **Virtual trials.** Each trial has its own population. Arms are paired on the same infants. Trials that enrolled ventilator-dependent infants (DART, Watterberg 2022, SToP-BPD, NO CLD) select those infants by their control-arm state.

## 검증 결과 · Validation (44/54)

| Group | Result | Highlights |
|-------|--------|-----------|
| Structural | 6/6 | the uninjured, replete infant deviates from ALV_ideal by at most 0.01 %; no non-finite values over 18 scenarios × 3 extreme infants; dexamethasone mass balance 0.89/0.89 mg/kg; GA gradient monotone |
| PK | 7/7 | caffeine t½ 112 h (101), trough 15.3 mg/L; dexamethasone t½ 8.6 h (8.6); Tyson retinol < 0.70 µmol/L in 51 % (54 %) vs 26 % (25 %) |
| Fitted | 9/9 | survival at 24 and 28 weeks, BPD at 26 weeks, CAP, VTV, PREMILOC, SUPPORT, Tyson, Baby-OSCAR |
| Held-out | 16/26 | NEUROSIS BPD RR 0.69 (0.74), PLUSS +3.7 pp (+2.7), DART O2 at 36 weeks −6.3 pp (−6), early dexamethasone RR 0.82 (0.72; CI to 0.82), Watterberg 2022, SToP-BPD, AZTEC null, Ballard Ureaplasma −20 pp (−21), NO CLD, CAP weight −23 g (−23) |
| Falsifiers | 6/6 | furosemide lowers FiO2 but not 36-week BPD; zero-effect versions of caffeine, GR and retinoate give an RR of exactly 1; earlier treatment beats later |

**Recorded misses (10):**

| Check | Model | Observed |
|-------|-------|----------|
| Stoll 2010 BPD, 2003–07 era | 0.62 | 0.42 |
| CAP: positive pressure stopped earlier | −2.0 weeks | −1.0 week |
| NEUROSIS death RR | 0.86 | 1.24 |
| Yeh 2016 (intratracheal budesonide) RR | 0.92 | 0.58 |
| DART extubation gain | +86 pp | +48 pp |
| LISA RR (two checks) | 0.84–0.87 | 0.57–0.59 |
| NeOProM death RR | 1.38 | 1.17 |
| Baby-OSCAR RR | 0.95 | 1.09 |
| BeNeDuctus | +3.9 pp | −17.6 pp |

The model cannot make early PDA treatment harmful, and it cannot reproduce Yeh 2016 and PLUSS at the same time.

## 실행 · How to run

```r
# from bronchopulmonary-dysplasia/
source("bpd_mrgsolve_model.R")
BPD_simulate_scenarios()                 # 18 scenarios, 25-week reference infant
BPD_timing()                             # same exposure started on day 1 ... 28
source("bpd_trials.R"); pop <- .mk_pop("cap", 300, 2026)
r <- bpd_trial(pop, list(), list(ev = bpd_ev$caffeine(3))); r$ctl; r$trt
shiny::runApp("bpd_shiny_app.R")
```

`Rscript bpd_fit.R` takes about 10 min; `Rscript bpd_validation.R` about 3 min.

## ⚠️ 면책 · Disclaimer

This is a research and teaching model. Its parameters are partly assumed, and the misses are listed above. It must not be used to dose or treat any infant.
