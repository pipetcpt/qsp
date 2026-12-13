# 방광암 (Bladder Cancer / Urothelial Carcinoma, BLCA) — QSP Model v2.0

> **Third independent build**, kept as a cross-check. The canonical model is in [`../`](../); see [`../blca_validation_report.md`](../blca_validation_report.md) §7.
> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../../README.md](../../README.md) · 분류: 비뇨기종양
> **Validated and rebuilt:** 2026-12-13 (v1 → v2, see [`blca_validation_report.md`](blca_validation_report.md))

Urothelial carcinoma covers non-muscle-invasive disease (NMIBC: Ta/T1/CIS) and muscle-invasive and metastatic disease (MIBC/mUC). The key biology is FGFR3 alteration in luminal-papillary tumours, TP53/RB1 loss in high-grade disease, and IFN-γ-driven PD-L1 immune evasion. Treatment ranges from intravesical BCG to platinum-gemcitabine, PD-1/PD-L1 blockade (including avelumab maintenance), erdafitinib, and enfortumab vedotin with or without pembrolizumab. This model covers both settings: a virtual-trial TGI/QSP model of metastatic disease, and an NMIBC/BCG recurrence module.

## Validation status

| | |
|---|---|
| Verdict | **FAIL → PARTIAL (v2)**. v1 never compiled. Once patched, its tumour grew to 10⁴⁶ mm, and BCG, GC and EV returned NaN. No number in v1 came from a working model. |
| Checks | **58/82** pass: structural 7/7, PK 15/15, fitted 12/14, held-out 23/43, falsifier 1/3 (`blca_validation.R` → `blca_calibration.csv`). The misses are listed in the report, §3. |
| References | **71/71** PMIDs verified against PubMed (`scripts/validate_refs.py`) |
| Shiny | 100/100 outputs render in `testServer` (5 input sets); all 8 tabs open in headless Chromium |

## Mechanistic map

[![BLCA QSP mechanistic map](blca_qsp.png)](blca_qsp.svg)

The map has 180 nodes, 253 edges and 18 clusters: risk factors, molecular alterations, signalling, tumour microenvironment, immunity, PK, PD, outcomes and biomarkers. At validation a cluster was added that mirrors the v2 ODE model term for term, together with a legend (tee = inhibition, dashed = drug action, dashed outline = map only).

## mrgsolve model (`blca_mrgsolve_model.R`)

Time unit: **day**. Tumour size is the RECIST sum of longest diameters (mm), so ORR, PFS and OS are read on the trials' own scale. The model has 39 ODE states:

| Layer | States | Notes |
|---|---|---|
| PK (15) | cisplatin, gemcitabine, carboplatin, docetaxel; pembrolizumab, atezolizumab and avelumab (2-cmt each); erdafitinib (gut, central); enfortumab vedotin (2-cmt) → free MMAE | Label / popPK values. Carboplatin CL = GFR + 25 (Calvert). |
| Tumour (3) | sensitive TS, cross-resistant TR, killed-but-measured TD | Untreated net growth = KG exactly. TD clears with t½ ~10 d. |
| Immunity (6) | effector CD8, IFN-γ, PD-L1, Treg, MDSC, immunogenic antigen | PD-1 signal = PD-L1 × (1−RO_PD1)(1−RO_PDL1). The kill is a switch-like Hill function. Effector support is antigen-limited. Gemcitabine depletes MDSC. |
| Biomarkers (7) | ctDNA, serum phosphate, Friberg neutrophil chain (5) | Erdafitinib raises phosphate via FGF23. GC neutropenia. |
| Hazards (2) | death, new lesions | Death hazard ∝ viable SLD × frailty |
| NMIBC (6) | BCG lumen, attached BCG, inflammation (IL-8), Th1 memory, field risk, recurrence hazard | SWOG 8507 maintenance simulated as delivered (16 % completed all courses) |

API:
- `blca_population(n, setting)` with settings `1L`, `1L_inel`, `2L` and `3L`.
- `blca_trial(pop, regimen, horizon, scan, t0)` returns ORR, CR, PFS and OS per patient. Treatment stops at progression.
- `blca_hr()` and `blca_median()`.
- `blca_run()` for a single patient.
- `blca_bcg_cohort()` for NMIBC.

Regimens: untreated, gemcitabine, GC q28/q21, gem-carbo, platinum by CrCl, docetaxel, pembrolizumab, atezolizumab, avelumab, erdafitinib, EV, and EV + pembrolizumab.

### Calibration and validation

**Fitted (one published number each):**
- Stadler 1997 gemcitabine ORR.
- von der Maase 2000: GC ORR, OS and grade 3/4 neutropenia.
- EORTC 30986: gem-carbo ORR and OS.
- KEYNOTE-045: chemotherapy ORR and OS, and pembrolizumab ORR.
- EV-301: EV ORR and chemotherapy OS.
- BLC2001: ORR.
- Dosne 2022: day-14 phosphate.
- EORTC risk tables: 1-year recurrence.
- SWOG 8507: induction RFS.

**Held out, passing:**
- KEYNOTE-045: OS HR 0.83 (0.73). PFS HR 0.83 (0.98; no PFS benefit despite the OS benefit). PD-L1-high OS HR 0.59 (0.57).
- KEYNOTE-052 ORR overall and in PD-L1-high patients. IMvigor210 cohort 1 ORR and PFS.
- JAVELIN Bladder 100: OS HR 0.58 (0.69) and both OS medians.
- EV-301: OS HR 0.82 (0.70) and medians.
- THOR: OS HR 0.80 (0.64) and both OS medians.
- BLC2001: PFS.
- EV-302: chemotherapy PFS.
- SWOG 8507: maintenance/induction RFS ratio.
- All 15 PK checks.

**Main misses:**
- EV + pembrolizumab is under-predicted (EV-302 OS HR 0.67 vs 0.47).
- The JAVELIN PFS HR is too strong (0.34 vs 0.62).
- The IMvigor211 PD-L1-high comparison is wrong: the model has no PD-L1-linked chemotherapy benefit.
- Third-line PFS HRs (EV-301, THOR) are too flat.
- The EV CR rate is too low.
- Long-horizon NMIBC recurrence is off.

## Shiny dashboard (`blca_shiny_app.R`)

The app has 8 tabs: patient profile · PK and receptor occupancy · tumour & immunity · clinical endpoints (virtual trial, waterfall, KM) · scenario comparison (HRs vs a reference arm) · biomarkers (ctDNA, phosphate up-titration, ANC, survival) · NMIBC/BCG · about. It sources the model file.

## Usage

```r
source("blca_mrgsolve_model.R")
pop <- blca_population(300, "2L")
e <- blca_trial(pop, "pembro", horizon = 1095, scan = 63)
blca_summary(e, 1095)
shiny::runApp("blca_shiny_app.R")
```

```bash
Rscript blca_validation.R > blca_validation_output.txt   # 82 checks
dot -Tsvg blca_qsp.dot -o blca_qsp.svg && dot -Tpng -Gdpi=150 blca_qsp.dot -o blca_qsp.png
```

## Files

| File | Description |
|------|-------------|
| [blca_qsp.dot](blca_qsp.dot) / [.svg](blca_qsp.svg) / [.png](blca_qsp.png) | Mechanistic map |
| [blca_mrgsolve_model.R](blca_mrgsolve_model.R) | mrgsolve model v2.0 + virtual-trial engine |
| [blca_validation.R](blca_validation.R) · [blca_calibration.csv](blca_calibration.csv) · [blca_validation_output.txt](blca_validation_output.txt) | 82 checks |
| [blca_validation_report.md](blca_validation_report.md) | Validation report |
| [blca_shiny_app.R](blca_shiny_app.R) · [blca_shiny_test.R](blca_shiny_test.R) | Dashboard and its testServer script |
| [blca_references.md](blca_references.md) | 71 verified references |

---

*Educational and research model, not for clinical decision-making.*
