# Alport syndrome QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-11 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (2026-06; 25 compartments, hours) → **v2.0** (31 ODE states, days from birth; rebuilt) |
| Verdict | **FAIL → PASS (v2).** v1 could not be sourced or compiled; patched, every genotype reached kidney failure within a year. v2 passes 43/43 calibration, held-out and structural checks. Shiny: 54/54 renders under 3 input sets, all 9 tabs viewed in Chromium. References: 55/55 PMIDs verified (v1: 12/40). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source()` the shipped `.R` file, then `mread()`, then patched until it ran. | `source()` failed: the file was raw mrgsolve code (`$PROB` at line 43), not R. `mread()` failed: all 25 compartments were declared in both `$CMT` and `$INIT`, and `$ODE` assigned to a state (`FIBROSIS = 1.0`). The Shiny app called `mread("alp_mrgsolve_model.R")` and so never ran. |
| ODEs | Ran the patched v1 untreated for each genotype. | Rate constants written per hour (e.g. `K_GBM0` 0.0003/h = 2.6/y) on an hourly clock: the reference XLAS male went from eGFR 100 to 2.8 within one year, and ESKD came at 0.42-0.81 years for every genotype, including heterozygous ADAS. TGF/miR-21 amplification was unbounded (TGF reached 10^88). The solver failed at 1.6-6.7 years. |
| Scenarios | Ran v1 drug scenarios. | Ramipril and sparsentan runs aborted in lsoda (repeated error-test failures). The scenario list in the Shiny app had no code behind it (scenario comparison was a placeholder plot). |
| Calibration | v2: 43 checks in `alp_validate()`, written to `alp_calibration.csv`. | 43/43 pass (27 fitted, 12 held out, 4 structural). |
| Shiny | All 18 outputs forced under 3 input sets in `testServer`, then the app was launched and every tab opened in Chromium. | v1 needed `DT`, had a placeholder comparison tab and plotted only one drug. v2: 54/54 renders, 0 output errors, 9 tabs, sources the model file. |
| Map | Checked direction, inhibition semantics, cluster membership and consistency with the v2 ODEs. | RAAS chain ran backwards (glomerular hypertension → efferent constriction → RAAS activation); ET-1 had no input; MMP, AT1 → podocyte injury and the SGLT2i podocyte/tubular terms used by the model were absent; 65 cross-cluster edges were declared inside clusters; PK nodes had no parameters; 5 dark PK nodes had black text. All fixed; a cluster for the ODE states added; re-rendered (130 nodes, 13 clusters, 0 warnings). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 28/40 PMIDs pointed at unrelated papers (e.g. anorectal cancer in COVID-19, probiotics for diarrhoea, pirfenidone in RA-ILD). Rebuilt from PubMed metadata with the calibration sources added: 55/55 verified. |

## 2. Defects found in v1

1. **Not runnable.** Not valid R; duplicated `$CMT`/`$INIT`; assignment to a state in `$ODE`.
2. **Wrong time scale.** Disease rates in 1/h made Alport a one-year disease for every genotype.
3. **Unbounded feedback.** The TGF-β/miR-21 loop had loop gain > 1 with no saturation.
4. **eGFR built from a flag.** The bardoxolone "pseudo-rise" was multiplied by an informational flag `BARD_CV_RISK_SIGNAL`.
5. **Lademirsen was given a 40 % anti-fibrotic Emax** "attenuated per HERA" without any calibration; HERA showed no effect.
6. **Podocyte loss term** used `(1 - GBM + 1)`, i.e. damage increased as integrity was preserved.
7. **No genotype calibration**: severity was a hand-picked multiplier; female mosaicism was a single number.
8. 28/40 references wrong; the README described a 24-compartment, 10-scenario model that had never run.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time | Days from birth; age-dependent weight and BSA; allometric PK; paediatric doses BSA-scaled. | — |
| Genotype | `COL` = functional α345(IV) network fraction. GBM damage ∝ (1−COL)^3, switched on by the postnatal isoform switch (age constant 3 y). XLAS females: COL ~ Beta(7, 2.3) for X-inactivation. | Kalluri 1997; Jais 2003 |
| Kidney | GBM damage → MMP → podocyte loss (∝ GBM × PGC^1.5 × AT1 signalling × ROS) → Wiggins threshold sclerosis (PL50 0.35) → nephron loss → hyperfiltration and Ang II rise → PGC: a closed positive-feedback loop. TGF-β/miR-21 saturating; fibrosis adds nephron loss. | Wiggins 2005; Zeisberg 2006 |
| Albuminuria | Structural GBM leak (pressure-insensitive) plus podocyte-loss leak × PGC^2.5, saturating at 3,500 mg/g. The split was needed to reproduce EARLY PRO-TECT. | Gross 2020 |
| Drugs | Ramipril, losartan, sparsentan (AT1 + ETA), dapagliflozin (2-compartment; PGC −33 %, podocyte and tubular protection), finerenone (MR share of leak and TGF), bardoxolone (Nrf2 effect compartment t½ 15 d), lademirsen (kidney tissue, 79 % miR-21 knockdown, small causal weight of miR-21). | see references |
| Population | `alp_pop`: IIV on progression (ω 0.30) and cochlear rate (ω 0.60); genotype-specific COL spread. | — |
| Driver | `alp_run`, `alp_dose`, `alp_events`, `alp_pop`, `alp_trial`, `alp_early_protect`, `alp_scenarios` (15), `alp_validate`, `main_alp` → `alp_calibration.csv`, `alp_validation_output.txt` | — |

## 4. Key v2 results

- **Natural history:** typical ESKD 21.5 y (truncating XLAS male), 26.9 y (splice), 31.9 y (missense), 22.3 y (ARAS); virtual cohorts give P(ESKD < 30 y) 94/64/38 % (Jais 2000: 90/70/50 %), XLAS female median kidney survival 64.8 y (Yamamura 2017: 65) and 11.7 % ESKD before 40 (Jais 2003: 12 %), ADAS median 66.5 y (Furlano 2021: 67). Hearing loss before 30 y: 90 % truncating, 58 % missense (Jais 2000: 90 %, 60 %).
- **ACE inhibition (Gross 2012):** untreated ESKD 21.4 y; ramipril from overt proteinuria delays ESKD by 13.0 y (sibling-pair estimate 13 y); from impaired function 24.6 y (observed 25). UACR −38 % at 1 y (Proesmans 2004: −38 %).
- **EARLY PRO-TECT (held out):** virtual trial with quarterly spot-UACR noise (CV 50 %) gives HR 0.34 for stage progression (observed 0.51; Bayesian 0.52, 0.19-1.39).
- **CARDINAL:** eGFR difference 7.9 (wk 48), 7.4 (wk 100), 4.7 and 4.5 after 4 weeks off drug (observed 9.2, 7.4, 5.4, 4.4).
- **HERA (held out):** placebo slope −6.1, lademirsen − placebo +0.04 mL/min/1.73 m²/y (observed −5 vs −5).
- **DAPA-CKD (no T2D):** dip −2.03, chronic slope benefit 1.27 (observed −2.01, 1.29).
- **DUPLEX (held out):** sparsentan reduces UACR 15 points more than ARB at week 36; 2-year eGFR slope difference 0.40 (observed 0.3, CI −1.7 to 2.4).

## 5. Remaining misses and limits

- **Gross 2012 cohort medians cannot be matched together with EARLY PRO-TECT.** Fitting the registry's 22 → 40 y shift made the RCT hazard ratio ≈ 0.01. v2 is fitted to the less confounded sibling-pair delay (13 y), so treatment from proteinuria gives ESKD at 34 y, not 40.
- **Late decline is steep.** In the truncating XLAS male, eGFR falls from 60 to 15 in ~3 years (≈ −15 mL/min/1.73 m²/y); good longitudinal data for untreated adolescents are scarce.
- **Microalbuminuria appears early** (3.8 y in the typical truncating male); the onset of albuminuria in XLAS boys is variable and was not a fitted target.
- **ADAS eGFR slope** is −2.3 vs −1.46 (passes the −2.6 to −0.8 range only).
- **CARDINAL** week-48 difference is at the low end (7.9 vs 9.2); bardoxolone PK constants are assumptions and the effect is carried by a fitted effect compartment. The hemodynamic vs structural split of bardoxolone's effect is not identifiable from these data, and the drug was not approved.
- **Finerenone, dapagliflozin and sparsentan** are calibrated to non-Alport CKD trials (FIDELIO in diabetic CKD, DAPA-CKD, DUPLEX in FSGS). Their long-term paediatric benefits in scenarios 10-15 (e.g. ESKD 44.6 y with ramipril + dapagliflozin) are extrapolations.
- **Cochlea and lens** are logistic damage processes driven only by genotype; the sparsentan ETA effect on hearing comes from mouse data (Cosgrove 2023) and is a prediction. Lenticonus timing is not calibrated.
- Hematuria, hypertension, transplantation and post-transplant anti-GBM disease appear in the map only.
