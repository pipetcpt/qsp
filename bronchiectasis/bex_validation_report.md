# Bronchiectasis QSP model — validation report
# 기관지 확장증 QSP 모델 — 검증 보고서

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (16 "compartments", never compiled) → **v2.0** (25 ODE states in days, rebuilt, plus a virtual-trial layer) |
| Verdict | **FAIL → PASS (v2), with recorded misses.** **53/56 checks** pass: structural 7/7, PK 10/10, fitted 4/4, held-out 28/31, falsifier 4/4. References **43/43** verified (v1: 15/51). Shiny **84/84** outputs render under 6 input sets; 9/9 tabs open in Chromium with 0 output errors. Map corrected and re-rendered (183 nodes, 17 clusters, 39 inhibition edges). |

To reproduce (from `bronchiectasis/`):
1. Fitting: `Rscript bex_fit.R > bex_fit_output.txt`, about 10 min, on a training population (seed 11, n = 80 per trial). It writes `bex_fit.csv`, which the model reads.
2. Validation: `Rscript bex_validation.R > bex_validation_output.txt`, under 2 min, on an independent population (seed 2026, n = 200 per trial). It also writes `bex_calibration.csv`.
3. Shiny: `Rscript bex_shiny_test.R` (testServer), then `shiny::runApp("bex_shiny_app.R")`.

---

## 1. v1 as found · v1 상태

| Area | Finding |
|------|---------|
| Code | `mcode()` failed: `capture FEV1 FEV1_pct …` was written as a statement at the end of `$TABLE`, after the same names had been declared as `double`, and it also listed compartments (IL8, NE, MCC, AD, BIOFILM, EXAC). **No number in the v1 directory came from a working model.** |
| Initial conditions | Patched to compile, every `init(mod, BACT = 0.7, …)` passed to `mrgsim(init = …)` was ignored ("found nothing to update: init"), because `$MAIN` reset the initial values. All scenarios, including the "acute exacerbation" one, started from the same defaults. |
| Steady state | The untreated patient was not at rest: bacterial load rose 50-fold (1e7 → 5e8 CFU/mL) in 30 days. The airway-damage repair term `kAD_repair·(1 − AD)` had the wrong sign, so damage ran to **−170** and FEV1 to **86,668 mL (3,611 % predicted)** at 2 years, in every arm. |
| Exacerbations | The exacerbation state was triggered only above 70 % of Bmax, which the load never reached: `EXAC` stayed 0 in every scenario, so the model had no exacerbation output at all. |
| PK / units | Hourly constants (Ka 0.5 h⁻¹, CL 22 L/h, ke 0.8 h⁻¹) were integrated on a day axis, so azithromycin peaked at 1.5 days. In scenario 5, "tobramycin BID" was dosed every 2 days (`freq_TIP = 0.5`). The drug effects were switched by 0/1 flags rather than by dose. |
| Scenarios | The 5 long-term scenarios were indistinguishable: FEV1 3,611–3,737 % predicted at 2 years. No output was compared with any trial. |
| References | **15/51 PMIDs** correct. 36 pointed to unrelated records (rhDNase → lung-sound spectra, BSI multidimensional → masticatory behaviour, ETI → pembrolizumab, azithromycin popPK → circularly polarised photons) or were invented ("Brilliant models: investigational solutions", "alvelestat in bronchiectasis phase 2", "Boosting effect of ciprofloxacin"). EMBRACE was attributed to the 2019 IPD meta-analysis, and BLESS and BAT had swapped PMIDs. |
| Map | `splines=ortho` dropped every edge label. EMBRACE was labelled "↓29 %" (the trial's rate ratio was 0.38) and "250 mg 3×/wk or 500 mg daily (EMBRACE, BLESS)" (EMBRACE used 500 mg 3×/wk; BLESS used erythromycin). Oral ciprofloxacin was drawn as lowering exacerbation frequency. Dornase alfa was drawn as beneficial, although it increased exacerbations in idiopathic bronchiectasis (O'Donnell 1998). Brensocatib, the first approved disease-specific drug, was absent. |
| Shiny | It embedded its own second copy of the model (same defects) and needed shinydashboard, plotly and DT. |

## 2. v2 design · v2 설계

The time unit is the day. The disease states are relative to the patient's own untreated baseline (= 1), so the untreated patient is an exact fixed point; absolute read-outs (log10 CFU/mL, NE µg/mL, IL-8 ng/mL, FEV1 L) are computed from baseline covariates. Every parameter is tagged `[LIT]`, `[FIT Cn]` or `[ASSUMED]` in `bex_mrgsolve_model.R`.

1. **PK (13 states)**:
   - azithromycin, oral 2-compartment: F 0.37, CL 630 mL/min, Vss 31 L/kg (Foulds 1990; label);
   - brensocatib, oral 2-compartment from the patient popPK (Chalmers 2022: CL/F 5.6 L/h, Vc/F 196 L, Vp/F 80.6 L);
   - inhaled antibiotic in sputum (tobramycin: 12 % deposited, sputum Cmax ~1,200 mg/L; Geller 2002). The systemic 11.7 % is dosed directly into a serum compartment. Colistimethate and ciprofloxacin DPI use the same structure with their own dose, deposition and sputum EC50;
   - oral ciprofloxacin (sputum = plasma; Begg 2000); dornase alfa and mannitol as airway K-PD amounts;
   - an exacerbation trigger XT, dosed as an event, that raises bacterial carrying capacity and IL-8 drive and decays with t½ ~4.6 d.
2. **Vicious cycle (12 PD states)**:
   - planktonic bacteria grow logistically and exchange with an antibiotic-tolerant biofilm pool (2 % of planktonic sensitivity). They are cleared by mucociliary clearance and by neutrophils, and their carrying capacity scales with mucus burden;
   - IL-8 (driven by bacteria and by NE, inhibited by macrolides) recruits airway neutrophils;
   - active NE = neutrophils × NSP content of newly released neutrophils. NSP content passes through three marrow-maturation transit states (MTT 14.5 d), reduced by DPP-1 inhibition (IC50 394 nM, Hill 0.70; Palmér 2018);
   - NE injures ciliary function and drives mucin secretion; mucus is cleared by MCC, which hydration (mannitol) and DNA cleavage (dornase, scaled by the DNA share of viscosity FDNA) improve. Dornase also releases DNA-bound NE (Shah 1996);
   - DMG: structural FEV1 loss = ageing (25 mL/yr) + disease-attributable decline, half driven by NE and half by exacerbation hazard;
   - CUMH: expected exacerbations, `LAM0 · HR(t)`, with `HR = HV + (1 − HV) · B^GB · NE^GN · MUC^GM`. HV = 0.2 is the share of the hazard that does not depend on the airway state (viral and other triggers).
3. **Virtual trials.** Each trial has its own population: placebo exacerbation rate with gamma heterogeneity (shape 1.5), share with chronic *P. aeruginosa*, bacterial density, NE, FEV1 and decline. The rate ratio is the paired expected-count ratio (treated / placebo) on the same virtual patients. The exacerbation-free share is the mean of exp(−CUMH).

Fitted parameters (`bex_fit.R`, training population; 4 parameters fitted to 4 published numbers):

| Tag | Parameter | Target | Value |
|-----|-----------|--------|-------|
| C4 | maximum kill rate of inhaled antibiotic, KMAX | tobramycin day 28: −3.0 log10 vs placebo (between Barker 2000 −4.54 and Guan 2023 −1.74) | 8.92 /d |
| C1 | hazard exponent on bacterial load, GB | exacerbation risk 1.20 per log10 CFU/mL (Chalmers 2012) | 0.019 |
| C2 | hazard exponent on active NE, GN | ASPEN brensocatib 10 mg RR 0.79 | 0.017 |
| C3 | hazard exponent on mucus burden, GM | EMBRACE azithromycin RR 0.38 (macrolide Emax fixed at 0.8) | 1.44 |

A first fit (bacterial weight to PROMIS-I, macrolide Emax free) was degenerate: GB went to 0 and the macrolide Emax to its bound of 1. The bacteria → IL-8 coupling (exponent 0.5) made the load–risk gradient about 3 per log, against 1.20 observed. That exponent was lowered to 0.1, and the observed gradient was made a calibration target. PROMIS-I then became a held-out check. No parameter was changed after the held-out results were seen.

**Interpretation of the fit.** The direct weights on bacterial load and on NE are small (0.02). Almost all of the exacerbation risk the treatments remove passes through **mucus burden** (GM 1.44), which bacteria and NE drive through neutrophils, cilia and mucin. ASPEN's modest RR (0.79), against a modelled 44–61 % fall in sputum NE, also says that NE matters mostly indirectly. This is the model's main structural conclusion, and also its main identifiability limit: the data used cannot separate direct and mucus-mediated risk.

## 3. Results · 결과 (`bex_calibration.csv`)

| Group | Model vs observed |
|-------|-------------------|
| Structural 7/7 | no-drug drift 4e-16 over 2 y (typical and 50 heterogeneous patients); untreated exacerbations = LAM0 and FEV1 decline = DECL exactly; 16 regimens × 3 extreme patients: 0 non-finite values, min state −1.4e-10; HR stays above HV (min 0.30) |
| PK 10/10 | azithromycin Cmax 0.32 mg/L (0.4), terminal t½ 65 h (68); brensocatib AUCτ 1,788 (1,760) and 4,471 (4,540) ng·h/mL, Cmin 138 (140), Tmax 1.5 h; tobramycin sputum Cmax 1,116 mg/L (1,237), serum 1.26 mg/L at 1 h (0.95); ciprofloxacin Cmax 2.0 mg/L, t½ 4.0 h |
| Fitted 4/4 | gradient 1.20 per log; ASPEN 10 mg 0.784; EMBRACE 0.380; tobramycin −3.0 log10 |
| Held-out macrolides 5/6 | BAT ≥ 1 exacerbation 44 % (46 %) vs placebo 72 % (80 %); **IPD 0.354 (0.49, CI 0.36–0.66) — miss**; IPD *P. aeruginosa* subgroup 0.37 (0.36); IPD FEV1 +88 mL (+67, n.s.); 250 mg 3×/wk weaker than daily (RR ×1.36) |
| Held-out brensocatib 9/9 | ASPEN 25 mg 0.70 (0.81, CI 0.69–0.94); 25/10 mg ratio 0.90 (~1.03); exacerbation-free 40 % (40.3 %) vs 47 % (48.5 %); placebo FEV1 −56 mL (−62); FEV1 vs placebo +31 mL at 10 mg (+11) and +43 at 25 mg (+38); WILLOW 0.80 (0.64) and 0.73 (0.75) |
| Held-out inhaled antibiotics 6/7 | PROMIS-I 0.47 (0.61, CI 0.46–0.82); RESPIRE 2 14-d 0.92 (0.83), 28-d 0.88 (0.55); meta-analysis mean RR 0.81 (0.81) and density −2.5 log10 (−2.32); **RESPIRE 1 14-d 0.92 (0.61) — miss** |
| Held-out mucoactives 4/4 | mannitol 0.85 (0.92, n.s.); rhDNase in idiopathic bronchiectasis RR 1.18 and FEV1 −22 mL vs placebo (both worse; O'Donnell 1998); the same parameters with DNA-rich CF-like sputum give RR 0.84 (benefit, Fuchs 1994) |
| Held-out biomarkers 5/6 | brensocatib 40 mg NSP reduction 55 % at day 28 (> 50 %), 90 % of steady state at 26 d (~25 d); NE rises 2-fold at exacerbation; ciprofloxacin lowers bacterial load by 1.1 log10 at day 14; azithromycin lowers sputum NE to 0.43× (Keir 2021: NETs fall); **NE with vs without ciprofloxacin at day 14 0.81 (< 0.8) — miss** |
| Falsifiers 4/4 | macrolide with Emax 0 → RR 1.000; inhaled antibiotic with KMAX 0 → RR 1.000; placebo FEV1 change = −DECL; azithromycin + tobramycin better than either alone |

### Misses (3/56), recorded rather than tuned away

| ID | Model | Observed | Interpretation |
|----|------:|---------:|----------------|
| H3 | 0.354 | 0.49 (0.36–0.66) | **Macrolides are slightly over-predicted outside EMBRACE.** EMBRACE (0.38, 6 months, frequent exacerbators) is the strongest of the three IPD trials; fitting GM to it carries that size of effect to the pooled 12-month population. BLESS used erythromycin, which the model treats as azithromycin. The miss is just outside the CI. |
| H16 | 0.92 | 0.61 (0.40–0.91) | **RESPIRE 1 14-day on/off is under-predicted.** In the model, 14-day cycles let the bacteria regrow from the biofilm pool within each off-period, so 14 d on/off ≈ no effect. The same regimen was 0.83 (n.s.) in RESPIRE 2, and the 28-day arms reversed the order in the two trials; the model cannot reproduce both trials, and lands near RESPIRE 2. |
| B5 | 0.81 | < 0.8 | Ciprofloxacin during an exacerbation lowers the bacterial load by 1.1 log but NE only by 19 % at day 14, because NE falls only as fast as neutrophils turn over and the weak bacteria → IL-8 coupling (exponent 0.1, set by the 1.20/log gradient) limits the drop. Chalmers 2017 reports NE as "responsive to antibiotics" without a number; the threshold here was a judgement. |

Other limits:
- **Continuous inhaled colistimethate eradicates** the modelled bacteria in the typical patient over a year (no resistance or persister floor). The HV floor keeps the hazard bounded, and PROMIS-I is still within its CI, but the long-term density under continuous therapy is not credible.
- Sputum NE and IL-8 baselines (10 µg/mL, 20 ng/mL) are assumptions; they only scale the read-outs.
- Inhaled-antibiotic products differ only in dose, deposition and an assumed sputum EC50; no product-specific PK data were fitted except tobramycin.
- The paired expected-count rate ratio ignores trial-level placebo response and dropout.

## 4. Shiny · Map · References

- **Shiny** (`bex_shiny_app.R`) sources the model file instead of embedding a copy and needs only shiny, ggplot2 and mrgsolve. It has 9 tabs: patient profile, PK, vicious cycle (PD), clinical endpoints, virtual trial, scenario comparison, biomarkers, acute exacerbation and calibration. `bex_shiny_test.R` renders all 14 outputs under 6 input sets (84/84). In headless Chromium, all 9 tabs open with 0 visible output errors (the only console message is a missing favicon).
- **Map** (`bex_qsp_model.dot`): `splines=true` restores edge labels; trial labels and doses are corrected (EMBRACE RR 0.38 and 500 mg 3×/wk, IPD 0.49, PROMIS-I 0.61, inhaled-antibiotic meta-analysis 0.81, mannitol n.s.); dornase alfa is marked harmful in non-CF bronchiectasis and its DNA-bound NE release is drawn; oral ciprofloxacin is drawn as treating exacerbations; a DPP-1/brensocatib cluster (PK, IC50, marrow maturation lag, adverse events) and an ODE-state cluster were added. Re-rendered to SVG and 150 dpi PNG: 183 nodes, 17 clusters, 39 inhibition edges.
- **References** (`bex_references.md`) were rebuilt: 43 entries in 7 sections, 43/43 PMIDs verified with `scripts/validate_refs.py`. Calibration, validation and parameter sources are tagged.
