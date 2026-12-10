# ADHD QSP Model (v2)
## Attention-Deficit/Hyperactivity Disorder · 주의력결핍과잉행동장애

> **Directory:** `adhd/` · **Abbreviation:** ADHD · **v1:** 2026-06-26 · **v2 (validated):** 2026-12-10
> **ICD-10:** F90 · **Prevalence:** ~5 % of children, ~2.5-4 % of adults

[![ADHD QSP mechanistic map](adhd_qsp_model.png)](adhd_qsp_model.svg)

v2 replaces the v1 model after the 2026-12-10 validation ([adhd_validation_report.md](adhd_validation_report.md)).
74 of 75 calibration and prediction targets fall within range ([adhd_calibration.csv](adhd_calibration.csv)).
Educational / research use only — not for clinical decision-making.

---

## Disease overview

ADHD is a neurodevelopmental disorder of persistent inattention and/or hyperactivity-impulsivity. Its pharmacology
centres on catecholamine signalling: dopamine (DA) and norepinephrine (NE) acting on the prefrontal cortex (PFC) and striatum.
PFC function follows an inverted U in D1 and α2A-adrenoceptor stimulation (Arnsten 2011). Too little catecholamine tone,
the untreated state, weakens working memory and inhibitory control. Too much, via α1/β receptors, impairs it again.

All licensed medicines raise catecholamine signalling, but by different routes:

| Drug | Mechanism in the model | Key consequence |
|------|------------------------|-----------------|
| Methylphenidate (IR, OROS) | Blocks DAT (max ~80 % on PET) and NET (more potent) | Raises striatal and PFC DA and PFC NE |
| Lisdexamfetamine → d-amphetamine | DAT/NET substrate: competes for uptake and causes efflux | Largest striatal DA rise; long day-time cover |
| Atomoxetine | Selective NET blocker (CYP2D6 metabolism) | Raises PFC NE **and** PFC DA (PFC DA is cleared by NET), not striatal DA; slower onset |
| Viloxazine ER | Moderate NET blocker | Smaller version of atomoxetine |
| Guanfacine ER | Selective postsynaptic α2A agonist; central sympatholytic | Strengthens PFC networks without α1 activation; lowers HR and BP |

## Model architecture (mrgsolve, 25 ODEs, hours)

| Block | States | Notes |
|-------|--------|-------|
| PK (11) | GUT_MPH C_MPH · GUT_LDX C_LDX C_AMP · GUT_ATX C_ATX · GUT_GXR C_GXR · GUT_VLX C_VLX | Apparent CL/F, V/F with allometric weight scaling. OROS = 22 % overcoat + 78 % zero-order over 6 h. LDX is hydrolysed in red cells (0.2948 mg d-amphetamine per mg). Atomoxetine CL/F and V/F depend on CYP2D6 activity |
| Effect sites (5) | CE_MPH CE_AMP CE_ATX CE_GXR CE_VLX | Brain equilibration |
| Synapse (3) | DA_S, DA_P, NE_P | Release over clearance by transporters. D2/α2 autoreceptor feedback. COMT genotype sets untreated PFC DA |
| Adaptation (2) | TOL, ADP | TOL: acute within-day tolerance (Swanson 1999). ADP: use-dependent PFC network consolidation, which gives NET drugs and guanfacine a weeks-long onset |
| Clinical (2) | PBO, RS | PBO: placebo/expectation. RS: rated ADHD-RS, updated only in waking hours (08-22 h) |
| CV (2) | HR, SBP | Peripheral sympathetic index (plasma NET block, amphetamine efflux) and guanfacine sympatholysis |

The untreated state is an exact steady state: drift is 0 over 60 days. CGI-S is derived as 1.5 + 0.09 × ADHD-RS.

## Calibration and validation (summary)

| Area | Result |
|------|--------|
| PK | MPH Tmax 1.9 h, t½ 2.5 h; OROS 18 mg AUC 32.7 (32.9) ng·h/mL; LDX d-amph Cmax 64/106/149 (53/93/134) ng/mL; ATX t½ 5.2/21.6 h, PM/EM exposure 11.7×; GXR Cmax 2.5 (2.55) ng/mL, t½ 14.6 (14.4) h; VLX Cmax,ss 1.4/2.8/5.7 (1.6/2.8/5.6) µg/mL |
| PET | DAT occupancy 22/35/49/61/66 % at MPH 5-60 mg (12/40/54/72/74 %); NET ED50 0.10 (0.14) mg/kg; ATX NET 90 % at 1.2 mg/kg |
| Lab school | Flat MPH profile loses 16 % of effect by 8 h; ascending = BID; LDX effective 1.5-13 h; OROS QD = IR TID |
| Trials (400 virtual patients/arm) | Biederman 2008 GXR −14.7/−16.1/−17.1 vs placebo −8.8 (−16.2/−16.4/−18.9 vs −8.5); Newcorn 2008 responders OROS 53 %, ATX 44 %, placebo 23 % (56/45/24 %); Cortese 2018 SMD LDX 0.88, OROS 0.72, ATX 0.56 (1.02/0.78/0.56); Adler 2008 adult LDX −15.4/−16.3/−16.8 vs −8.1 (−16.2/−17.4/−18.6 vs −8.2); Nasser 2022 adult VLX −2.9 (−3.8) |
| Onset | ATX week-1 effect = 43 % of week 8; LDX 82 % |
| CV | HR: ATX +4.0, LDX +4.0, OROS +2.8, GXR −4.8 bpm. SBP: +1.0 to +1.4 mmHg; GXR −3.3 mmHg |
| Miss | CYP2D6 PM vs EM efficacy: right direction (−0.4 points) but smaller than reported |

## Treatment scenarios (`adhd_scenarios`, 8 weeks, child 32 kg)

| Scenario | Wk 8 ADHD-RS (from 40) | Peak DAT / NET | ΔHR |
|----------|------------------------|----------------|-----|
| Untreated (no expectation) | 40.0 | — | 0 |
| Placebo | 31.6 | — | 0 |
| MPH IR 10 mg TID | 24.7 | 58 / 82 % | +2.7 |
| OROS-MPH 18→36→54 mg | 23.5 | 66 / 90 % | +3.3 |
| Lisdexamfetamine 30→50→70 mg | 21.6 | 66 / 66 % | +4.4 |
| Atomoxetine 0.5→1.2 mg/kg (EM / PM) | 25.8 / 25.0 | — / 90-99 % | +4.1 / +7.5 |
| Guanfacine ER 1→4 mg | 21.8 | — | −5.5 |
| Viloxazine ER 100→200→400 mg | 27.9 | — / 69 % | +2.3 |
| OROS-MPH 36 mg + guanfacine ER 2 mg | 18.3 | 61 / 85 % | −1.5 |
| LDX stopped after 6 weeks | back to 31.6 | — | 0 |
| OROS-MPH 36 mg, COMT Met/Met | 23.4 | 61 / 85 % | +2.8 |

## Shiny dashboard (9 tabs)

1 Patient profile · 2 PK · 3 PD key indicators (occupancy, synaptic DA/NE) · 4 Clinical endpoints (ADHD-RS, CGI-S, response) ·
5 Day profile (within-day effect and tolerance) · 6 Scenario comparison · 7 Biomarkers & safety (HR, SBP, PFC function) ·
8 Virtual trial (drug vs placebo) · 9 Validation table.

## Running

```r
# validation (writes adhd_calibration.csv; ~2.5 min) and scenario summary
Rscript adhd/adhd_mrgsolve_model.R

# dashboard (packages: shiny, mrgsolve, ggplot2)
shiny::runApp("adhd/adhd_shiny_app.R")
```

```r
source("adhd/adhd_mrgsolve_model.R"); mod <- adhd_load()
o <- adhd_run(mod, adhd_patients$child$par, list(ldx = list(mg = c(30, 50))), days = 28)
```

## Files

| File | Content |
|------|---------|
| `adhd_qsp_model.dot/.svg/.png` | Mechanistic map (154 nodes, 11 clusters, 194 edges; red tee = inhibition) |
| `adhd_mrgsolve_model.R` | v2 ODE model, dosing, scenarios, virtual population, `adhd_validate()` |
| `adhd_calibration.csv` | 75 targets with model value, range, source, pass/fail |
| `adhd_shiny_app.R` | Dashboard that sources the model |
| `adhd_references.md` | 56 PubMed-verified references |
| `adhd_validation_report.md` | 2026-12-10 validation report |
