# C3 Glomerulopathy (C3 신병증, C3G: DDD & C3GN) — QSP Model v2, independent second build

> **Cross-check build.** The canonical v2 is in the parent directory ([`../`](../)). This build was written in a parallel session without seeing it, and is kept for comparison (see [`../c3g_validation_report.md` §6](../c3g_validation_report.md)).

> Validated and rebuilt on 2026-12-13 by Claude Code (`claude-opus-5-5`). Verdict: **FAIL → PASS (v2), 41/58 checks on unseen seeds, with recorded misses.**
> See [`c3g_validation_report.md`](c3g_validation_report.md) for what v1 got wrong, what v2 reproduces and where it still fails.

| Deliverable | File |
|---|---|
| Mechanistic map (DOT / SVG / PNG 150 dpi) | [`c3g_qsp_model.dot`](c3g_qsp_model.dot) · [`.svg`](c3g_qsp_model.svg) · [`.png`](c3g_qsp_model.png) |
| mrgsolve ODE model (23 states, days) | [`c3g_mrgsolve_model.R`](c3g_mrgsolve_model.R) |
| Virtual populations and trials | [`c3g_trials.R`](c3g_trials.R) |
| Fit (5 parameters) | [`c3g_fit.R`](c3g_fit.R) → [`c3g_fit.csv`](c3g_fit.csv), [`c3g_fit_output.txt`](c3g_fit_output.txt) |
| Validation (58 checks) | [`c3g_validation.R`](c3g_validation.R) → [`c3g_calibration.csv`](c3g_calibration.csv), [`c3g_validation_output.txt`](c3g_validation_output.txt) |
| Shiny dashboard (9 tabs) | [`c3g_shiny_app.R`](c3g_shiny_app.R), test: [`c3g_shiny_test.R`](c3g_shiny_test.R) |
| References (54, all PubMed-verified) | [`c3g_references.md`](c3g_references.md) |

## 1. 질환 개요 (Disease in one paragraph)

C3 신병증(C3G)은 보체 **대안경로(AP)**의 유전적(CFH/CFI/CFB/C3 변이, CFHR 재배열) 또는 후천적(C3 신염인자 C3NeF, 항-factor H 항체) 조절 이상으로 C3 전환효소(C3bBb)가 과도하게 활성화되어 사구체에 C3 분해산물이 우세하게 침착되는 희귀 사구체신염이다. 전자현미경 소견에 따라 막내 리본형 침착의 **치밀침착병(DDD)**과 메산지움/내피하 침착의 **C3 사구체신염(C3GN)**으로 나뉜다. 미국 코호트에서 6년 내 약 40 %가 진행성 CKD 또는 말기신부전에 이르고(Bomback 2018), 이식 후 67-84 %에서 재발한다(Zand 2014; Regunathan-Shenk 2019). 표준치료는 RAAS 차단과 MMF + 스테로이드이며(KDIGO 2021), 근위부 보체 억제제인 **iptacopan**(factor B; APPEAR-C3G에서 위약 대비 단백뇨 35 % 감소)과 **pegcetacoplan**(C3/C3b; VALIANT에서 68 % 감소)이 3상에서 효과를 보였다. 반면 말단경로 차단(eculizumab)은 반응이 이질적이고, C5aR1 길항제 avacopan은 ACCOLADE에서 효과가 없었다.

## 2. 모델 구조 (v2)

- **PK (14 states):** iptacopan (2-compartment, label PK), pegcetacoplan (SC, Crass 2024), eculizumab, ravulizumab, avacopan, MMF → MPA, prednisone → prednisolone (effect site).
- **Disease (9 states):** autoreactive B cells → C3NeF; serum C3 mass balance; sC5b-9; glomerular C3 deposits with surface amplification; glomerular activity (C5-independent and C5 paths); UPCR; IF/TA; nephron fraction → eGFR.
- **Key mechanisms:**
  - Fluid-phase and glomerular-surface AP dysregulation are separate, so serum C3 can be normal while glomerular disease is active.
  - Iptacopan does not block classical/lectin C3 cleavage; pegcetacoplan does.
  - C5 inhibitors normalise sC5b-9 but leave C3 deposition unchanged.
  - MMF/steroids lower C3NeF over months and damp inflammation.
- **Initial state:** analytic steady state for each patient (untreated drift 0.000 %).
- Every parameter is tagged `[LIT]`, `[LIT label]`, `[FIT Cn]` or `[ASSUMED]` in the model file.

### Fitted to

APPEAR-C3G (baseline UPCR; UPCR ratio 0.649), VALIANT (UPCR ratio 0.319), iptacopan phase 2 C3 rise (×3.53), and the Bomback 2018 natural history (40 % late CKD/ESKD at 6 y).

### Reproduced without fitting (selection)

- APPEAR arms: −33 % vs +8 % (observed −30 % vs +8 %).
- VALIANT arms: −65 % vs +6 % (−67 % vs +3 %); week 52 −68 % (−67 %); placebo → pegcetacoplan −62 % (−54 %).
- Pegcetacoplan phase 2 C3, sC5b-9 and UPCR.
- ACCOLADE null result.
- Median time to graft recurrence: 14 months (14-28).

### Main misses

- Iptacopan phase 2 open-label effects (−57 %, eGFR +6.8).
- Eculizumab response rate.
- MMF/steroid and spontaneous remission.
- Recurrence in 100 % of grafts.
- Early ESKD in fast progressors.
- Low C3 prevalence 61 % vs 40 %.
- VALIANT responder rate and placebo eGFR fall.

## 3. 실행 방법

```bash
dot -Tsvg c3g_qsp_model.dot -o c3g_qsp_model.svg
dot -Tpng -Gdpi=150 c3g_qsp_model.dot -o c3g_qsp_model.png
```

```r
# from c3-glomerulopathy/second_build/ ; needs mrgsolve, dplyr, shiny
source("c3g_mrgsolve_model.R")          # builds the model, reads c3g_fit.csv
o <- c3g_sim(list(DAUT = 1.2), "Iptacopan 200 mg BID", days = 730)
plot(o$time, o$UP, type = "l")          # UPCR (g/g)
source("c3g_trials.R"); trial_appear(200, 1)$rel   # virtual APPEAR-C3G
shiny::runApp("c3g_shiny_app.R")
```

## 4. Shiny 탭

Patient profile · PK · Complement · Kidney PD · Clinical endpoints · Scenario comparison · Biomarkers · Virtual trials (APPEAR-C3G, VALIANT, ACCOLADE) · Calibration.

*Teaching and research model; not for individual treatment decisions.*
