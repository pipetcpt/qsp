# Central Precocious Puberty QSP model — validation report
# 중추성 성조숙증 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer`, headless Chromium (Playwright), Graphviz 2.43, Python 3 + numpy (independent RK4 transcription), PubMed E-utilities |
| Model version | v1 (44 ODEs; **never ran to completion in R**) → **v1.1** (same 44 ODEs, three corrections) |
| Verdict | **FAIL → PASS (v1.1).** **45/46 checks** pass (16 structural/code, 30 held-out; 1 recorded miss, already declared by the model). References **97/97** PMIDs verified. Shiny **120/120** outputs render over 8 input sets. Map re-rendered (196 nodes, 280 edges, 20 clusters). |

To reproduce (from `central-precocious-puberty/`):

1. Model + 12 analyses: `Rscript cpp_mrgsolve_model.R` (~20 s)
2. Checks: `Rscript cpp_validation.R > cpp_validation_output.txt` (~15 min; writes `cpp_calibration.csv`)
3. Shiny: `Rscript cpp_shiny_test.R`, then `shiny::runApp("cpp_shiny_app.R")`
4. Independent transcription: `python3 cpp_reference_check.py` (slow; writes `cpp_reference_output.txt`)
5. References: `python3 ../scripts/validate_refs.py cpp_references.md`
6. Map: `dot -Tsvg cpp_qsp_model.dot -o cpp_qsp_model.svg && dot -Tpng -Gdpi=150 cpp_qsp_model.dot -o cpp_qsp_model.png`

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| **Code (blocking)** | The model **compiles but does not run**. `main()` dies in the very first analysis: lsoda reports `excess work done on this call` (maxsteps 20000) and the simulation terminates. Cause: the growth plate is gated by a hard switch, `open_plate = (GPRES > 1e-6) ? 1 : 0`, together with a conditional `dxdt_GPRES`. At epiphyseal fusion the right-hand side jumps discontinuously, the untreated CPP girl hits it at ~11.5 y, and the solver stalls there with the default `hmax = 1` that `sim_cpp()` passes. Every number in README.md therefore came from the Python transcription, not from mrgsolve. |
| **Histrelin dosing** | `ev_hist()` *added* a fresh 50 mg reservoir every 365 days, while the implant only releases 65 µg/day (~24 mg/yr), and nothing removed the last implant. The reservoir accumulated to 167 mg and kept releasing drug until age ~20: scenario S5 gave menarche at **20.4 y** and a BMD Z nadir of **−2.17** (all other arms: menarche 12.8–13.3 y, nadir ≈ −0.45). The Python file already modelled replacement, so R and Python silently disagreed on this one formulation. |
| **Dose at `stop_age`** | All regimen builders used `floor((t1 - t0) / ii)` for `addl`, which places one extra dose exactly at the stated stop age (and, for daily oral drugs, one extra day). Treatment ran one interval longer than the label said. |
| **Menarche after stopping** | 5.6–8.0 months from the last depot, against a reported 12–18 months. The README declared this as disagreement #3 rather than fixing it. |
| **Header claim** | The model header stated that "across a virtual cohort the correlation between on-therapy growth velocity and realised adult-height gain is NEGATIVE". It is **positive and near-perfect** (r = +0.98, n = 60). README §8 already said so correctly (r = +0.997); only the header was stale, so the two files contradicted each other. |
| References | 97 numbered references, **97/97 PMIDs verified** against PubMed E-utilities (title similarity 1.0 for every entry). The three "NO_PMID" lines the script reports are prose bullets in the "where the model disagrees" section, not citations. This is the cleanest reference file encountered in this validation series so far. |
| Map | `cpp_qsp_model.dot` renders cleanly under Graphviz 2.43 (196 nodes, 280 edges, 20 clusters), uses `arrowhead=tee` on 41 inhibitory edges, and is consistent with the ODE structure. No corrections needed beyond the histrelin label. |

## 2. v1.1 changes · 수정 내용

1. **Smooth fusion gate.** `open_plate = GPRES / (GPRES + GPEPS)` with `GPEPS = 1e-3`, and `dxdt_GPRES` is now unconditional. The reserve decays exponentially to zero over days once it is nearly spent instead of being switched off, which removes the discontinuity. Adult heights are unchanged to < 0.01 cm (post-fusion height drift is exactly 0, check S4). The same change was made in `cpp_reference_check.py` so the two transcriptions stay identical.
2. **Histrelin implant replaced, not stacked.** `ev_hist()` now uses `evid = 8` (reset the compartment) each year and an explicit explantation (`amt = 0`) at `stop_age`. Reservoir ≤ 50 mg at all times, 0 after explant (check S7). Scenario S5 now gives menarche at 12.8 y and a BMD Z nadir of −0.45, in line with the other depots.
3. **No dose at `stop_age`.** `addl` is now `ceiling((t1 - t0)/ii - 1e-9) - 1` in every regimen builder, and `mrgsim(obsonly = TRUE)` so dose records do not appear as duplicate rows in the output (which was corrupting `approx()`-based read-outs with `ties` warnings).
4. **Endometrial time scale.** `KEND` 0.030 → 0.010 /d, `KENDO` 0.010 → 0.0033 /d (same steady state, 3× slower), `KENDE` 45 → 43 pg/mL to hold normal menarche at 12.8 y. Interval from last depot to menarche is now **11.3–13.9 months** (3-, 4- and 5-year treatments) against Pasquino 2008 0.9 ± 0.4 yr (PMID 17940112) and Hwangbo 2025 17.2 ± 5.5 months (PMID 40049673). Declared disagreement #3 is resolved.
5. **Header claim corrected** (see §4 below). No equation changed.
6. New files: `cpp_validation.R`, `cpp_validation_output.txt`, `cpp_calibration.csv`, `cpp_shiny_test.R`.

## 3. Checks · 검증 항목 (45/46)

Full table: `cpp_calibration.csv`; console log: `cpp_validation_output.txt`.

| Group | Pass | Notes |
|---|---|---|
| Structural / code (S1–S7, P1, P3, P5, T8, X1–X3, X6) | 16/16 | A normal child has BA = CA to within 0.13 y (girls) and 0.17 y (boys) **by construction**; plate reserve is monotone non-increasing (max derivative 5e-324); no growth after fusion; all 16 scenarios now run; no negative states; histrelin reservoir bounded; the agonist flares and the antagonist does not; `RS` collapses to 0.08 on therapy; the implant is exactly flat at 0.50 ng/mL; the sign flip is monotone; GnRHa is structurally useless in McCune-Albright while an AI gains 8.6 cm; Bayley-Pinneau over-predicts the model's own integral. |
| Natural history (N1–N13) | 12/13 | Normal girl: thelarche 10.3 y, menarche 12.8 y, adult height 163.9 cm, PHV at 11.2 y. Normal boy: 175.0 cm, PHV 13.1 y. Untreated CPP: ΔBA/ΔCA 1.76 at 7–9 y (Silverman baseline BA/CA 1.42), adult height 154.1 cm, basal LH 1.80 IU/L and uterus 7.7 mL at age 8 (normal girl 0.04 IU/L, 1.4 mL), BMD Z elevated. |
| On therapy (T1–T13) | 13/13 | Adult height 160.1 cm (Klein 2001: 159.8; Heger 1999: 160.6), gain +6.0 cm vs the untreated counterfactual (Carel 1999: +4.8 vs PAH, +8.3 vs historical). On therapy LH 0.29 IU/L, E2 5.8 pg/mL (Eugster 2007: 24.5 → 5.9), ΔBA/ΔCA 0.81, GV 4.4 cm/yr. Recovery: LH > 1 IU/L at 2.2 months, menarche 12.5 months after the last depot, at age 12.4 y. BMD Z nadir −0.21, adult −0.08. Boys: 170.3 cm (Klein 171.1; Cho 2026 173.6). |
| Pharmacology (P1–P7) | 7/7 | Leuprolide 3.75 mg q28d mean 0.95 ng/mL; flare resolved by day 28; nafarelin is the only formulation that fails (occupancy 0.32); every adequately dosed depot lands within 0.54 cm of the others, matching Fuld 2011 (no difference in E2, GV or bone age between depot doses). |
| Thesis (X1–X6) | 6/6 | Gain falls monotonically from +8.5 cm (bone age 7.0) to +0.2 cm (bone age 12.7); the slowly progressive variant gains +1.2 cm against +8.7 cm for the earliest-onset phenotype; an AI preserves testosterone (402 ng/dL) while removing E2 (4.0 pg/mL) in boys. |

### The one miss · 미달 항목

| Check | Model | Target | Interpretation |
|---|---|---|---|
| N6 peak growth velocity, normal girl | 7.4 cm/yr | 8–9 cm/yr | Already declared as disagreement #1 in README §12. The plate-reserve exponent `PGP = 0.45` that pins adult height also flattens the pubertal spurt. Adult height, bone age and the age at peak velocity (11.2 y) are all correct; only the peak is blunted. Not tuned away. |

## 4. Findings worth keeping · 주요 발견

- **The model had never been run in the tool it is written for.** It compiles, so a quick `mcode()` check would have passed; it simply cannot integrate past epiphyseal fusion. Everything quoted as a result came from the Python RK4 transcription. The lesson for this library: "compiles" and "runs the analyses" are different checks, and a fixed-step integrator will silently step over a discontinuity that an adaptive one stalls on.
- **A duplicated-dosing bug can hide behind a plausible number.** Histrelin's stacked reservoir did not produce an obvious error; it produced menarche at 20.4 years and a BMD Z of −2.17, which look like a safety signal for the formulation rather than a bug in `ev_hist()`. It was caught only by reading the reservoir state, not the endpoints.
- **The monitoring claim is half right, and the half that is wrong was stated most loudly.** Within one child, basal LH separates an adequate from an inadequate schedule by 338 % while growth velocity separates by 12 % — the trap is real. Between children, growth velocity tracks the realised height gain almost perfectly (r = +0.98), because both are driven by the plate reserve left at the start. README §8 had this right; the model header had it exactly backwards.
- **The endometrium, not the axis, sets the interval to menarche.** Gonadotropins and oestradiol recover within 1–3 months of the last depot in both v1 and v1.1; what takes a year is re-priming the endometrium. Slowing that one compartment three-fold moved the interval from 6 to 12.5 months with no change to any hormone trajectory.

## 5. Shiny and map

- `cpp_shiny_app.R` (10 tabs) renders **120/120** outputs over 8 input sets covering both sexes, all 9 formulations, the McCune-Albright and hypothalamic-lesion phenotypes, every add-on, and non-default height/bone age. Note: `renderTable` rows are labelled in Korean, so the app must be run under a UTF-8 locale (`LANG=C.UTF-8`); under the POSIX locale `tbl_endpoints` fails with "input string 1 is invalid UTF-8". That is an environment requirement, not an app bug. In headless Chromium all **10 tabs** opened with **0 visible output errors** and no page errors (the only console entry is a 404 for the favicon).
- `cpp_qsp_model.dot` needed only one correction (the histrelin node now says the implant is replaced and explanted). Re-rendered to SVG and 150 dpi PNG.

## 6. Limitations

v1.1 is a typical-patient model with a small virtual population and no inter-individual variability model for the axis itself. It has no age- or ethnicity-specific growth references, no adrenal or ovarian pathology other than the GNAS phenotype, no psychosocial outcome data behind the QoL index, and the BMD module is a Z-score relaxation rather than a bone-mineral-accrual model. The peak pubertal growth spurt is blunted (check N6). Aromatase-inhibitor monotherapy in boys still predicts a height gain that the Varimo 2019 randomised trial did not find (README §12 item 5).
