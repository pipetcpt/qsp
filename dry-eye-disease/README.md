# Dry Eye Disease (DED, 건성안) — QSP Model

> Integrated Quantitative Systems Pharmacology model of dry eye disease,
> linking tear-film hyperosmolarity, meibomian-gland (evaporative) and
> lacrimal-gland (aqueous-deficient/Sjögren) dysfunction, the innate→adaptive
> ocular-surface inflammatory cascade (dendritic cell → Th17/IL-17A → MMP-9),
> epithelial barrier breakdown, and corneal neurosensory dysfunction — with
> the modern topical pharmacology stack (cyclosporine, lifitegrast,
> loteprednol, perfluorohexyloctane, varenicline nasal spray, diquafosol) and
> the clinical endpoints used to track disease (OSDI, TBUT, corneal staining,
> Schirmer test, tear osmolarity, MMP-9).

| Deliverable | File |
|---|---|
| 🗺️ Mechanistic map (DOT) | [`ded_qsp_model.dot`](ded_qsp_model.dot) |
| 🖼️ Map (SVG)             | [`ded_qsp_model.svg`](ded_qsp_model.svg) |
| 🖼️ Map (PNG, 150 dpi)    | [`ded_qsp_model.png`](ded_qsp_model.png) |
| ⚙️ mrgsolve ODE model     | [`ded_mrgsolve_model.R`](ded_mrgsolve_model.R) |
| 📊 Shiny dashboard        | [`ded_shiny_app.R`](ded_shiny_app.R) |
| 📚 References             | [`ded_references.md`](ded_references.md) |
| ✅ Validation report      | [`ded_validation_report.md`](ded_validation_report.md) |
| 🧪 Calibration checks     | [`ded_calibration_checks.R`](ded_calibration_checks.R) → [`ded_calibration_results.csv`](ded_calibration_results.csv) |
| 🧪 Shiny test             | [`ded_shiny_test.R`](ded_shiny_test.R) |

---

## 1. Disease in one paragraph

Dry eye disease (DED) affects 5-50% of adults worldwide (TFOS DEWS II) and is
defined as a multifactorial disease of the ocular surface characterized by a
**loss of tear-film homeostasis**, accompanied by ocular symptoms in which
**tear-film instability and hyperosmolarity, ocular surface inflammation and
damage, and neurosensory abnormalities play etiological roles**. Two
overlapping phenotypes converge on the same vicious cycle: **evaporative DED**
(meibomian gland dysfunction → lipid-layer deficiency → increased evaporation)
and **aqueous-deficient DED** (lacrimal-gland dysfunction, often Sjögren-
associated → reduced tear production). Either route raises tear-film
**osmolarity**, which activates MAPK/NF-κB/NLRP3 signaling in ocular-surface
epithelium, triggering an **innate inflammatory cascade** (IL-1β, TNF-α,
MMP-9) that matures dendritic cells and primes an **adaptive Th17/Th1
response**; effector cytokines (IL-17A, IFN-γ) home back to the ocular
surface, causing **goblet-cell loss, epithelial barrier breakdown, and
further tear-film destabilization** — closing a self-perpetuating loop.
Chronic disease also damages **corneal sub-basal nerves**, producing
peripheral/central sensitization and **neuropathic ocular pain** that can
persist even as signs improve. Modern therapy targets specific nodes of this
cycle: **cyclosporine A** and **lifitegrast** dampen the DC/Th17 axis;
**loteprednol** provides rapid but time-limited broad anti-inflammatory
pulse therapy; **perfluorohexyloctane** is a non-drug evaporation barrier;
**varenicline nasal spray** stimulates reflex tearing via the trigeminal
parasympathetic pathway; and **diquafosol** (P2Y2 agonist, approved in
Japan/Korea) stimulates mucin and aqueous secretion directly.

## 2. Mechanistic clusters (11 in the DOT map, 100+ nodes)

1. Epidemiologic & environmental drivers (age, sex/androgen, screen time, CL wear, refractive surgery, autoimmune disease, BAK preservative toxicity)
2. Trilaminar tear-film homeostasis (lipid/aqueous/mucin layers, TBUT, evaporation)
3. Meibomian gland dysfunction (evaporative DED — keratinization, obstruction, gland dropout)
4. Lacrimal gland dysfunction (aqueous-deficient DED — Sjögren infiltrate, acinar apoptosis, reflex-arc impairment)
5. Hyperosmolar stress signaling (MAPK/NF-κB/NLRP3 inflammasome, ROS)
6. Innate inflammatory cascade (IL-1β/TNF-α/IL-6/IL-8/MMP-9, neutrophil recruitment, DC activation)
7. Adaptive immunity — self-perpetuating vicious cycle (DC maturation → Th17/Th1 → IL-17A/IFN-γ → ocular homing → chronic inflammation feed-forward)
8. Corneal neurosensory dysfunction (TRPM8 cold receptors, nerve loss, peripheral/central sensitization, neuropathic pain, photophobia)
9. Ocular-surface epithelial damage (goblet-cell loss, squamous metaplasia, apoptosis, barrier dysfunction, filamentary keratitis)
10. Topical & systemic drug PK/PD (cyclosporine, lifitegrast, loteprednol, perfluorohexyloctane, varenicline, diquafosol, punctal plugs, autologous serum, omega-3, thermal pulsation/IPL)
11. Clinical endpoints & biomarkers (OSDI, eye-dryness VAS, TBUT, Schirmer, corneal/conjunctival staining, tear osmolarity, MMP-9 POC, meibography, NEI-VFQ-25)

## 3. mrgsolve model v2.0 (25 ODE states, hours)

> **Validated 2026-12-18** (v1.0 → v2.0 rebuild). See [`ded_validation_report.md`](ded_validation_report.md):
> 51/52 calibration checks pass, 66/66 references verified, and 42/42 Shiny outputs render.

| Layer | States | Notes |
|---|---|---|
| Topical PK | `CSA_T/CSA_C`, `LIF_T/LIF_C`, `LE_T/LE_C`, `PFHO`, `DQS`, `LUB` | Drop (µg) → tear film (t½ 1.4 min) → 0.2 g ocular-surface tissue (µg/g). Every drop also delivers vehicle fluid. |
| Nasal / systemic PK | `VAR_N`, `VAR_P`, `NASV` | Varenicline 0.12 mg nasal: Cmax 0.32 ng/mL, Tmax 2.35 h (Nau 2021: 0.34, 2.0). The spray vehicle stimulates the nose mechanically. |
| Tear-film water balance | `OSM` | Inflow (1.03 µL/min × lacrimal capacity × neural drive) vs evaporation (0.14 µL/min × lipid-layer loss). Osmolarity saturates with the evaporation/inflow ratio. |
| Vicious circle | `INN`, `DC`, `TH17`, `MMP9` | Hyperosmolar/desiccation stress → innate cytokines → APC → Th17 → MMP-9. |
| Remodelling | `GC`, `BAR`, `LG`, `MG`, `NERVE`, `SENS` | Goblet cells, barrier (days–weeks); lacrimal gland, meibomian glands, nerves (months). |
| Safety / placebo | `IOP`, `PLAC` | Steroid IOP response. A masked-trial expectation response acts on symptoms only. |

Untreated patients are pre-equilibrated by `ded_init()`. Over one further year, drift is below 1e-9 across five phenotypes.
`ded_scenarios()` defines 12 regimens: untreated, vehicle, CsA 0.05 % and 0.09 %, lifitegrast, a 2-week loteprednol pulse, saline, PFHO, varenicline, diquafosol, hyaluronate, and loteprednol followed by CsA.

## 4. Shiny dashboard (8 tabs)

`ded_shiny_app.R` sources the model file, so the app always runs the validated model. Tabs: patient profile · PK · PD (inflammation) · clinical endpoints · scenario comparison · biomarkers (MMP-9, osmolarity, IOP) · virtual trials (calibration table) · about.

## 5. How to run

```r
setwd("dry-eye-disease")
source("ded_mrgsolve_model.R")
mod <- ded_init(ded_load(), MGD_SEV = 0.4, ADDE_SEV = 0.28)   # steady-state patient
out <- ded_run(mod, "csa05", dur_d = 182)                      # hourly output
shiny::runApp("ded_shiny_app.R")
```
```bash
Rscript ded_calibration_checks.R   # 52 checks -> ded_calibration_results.csv
Rscript ded_shiny_test.R           # renders every Shiny output
```

## 6. Calibration anchors (computed, not asserted)

| Source | Published | Model |
|---|---|---|
| Tomlinson 2009 tear flow, healthy / ADDE | 1.03 / 0.40 µL/min | 1.03 / 0.40 |
| Lemp 2011 osmolarity, normal / mild-mod / severe | 302 / 315 / 336 | 302 / 324 / 347 |
| GOBI tCFS and VAS treatment differences at wk 8 | −0.97 / −7.6 | −1.19 / −4.4 |
| MOJAVE saline arm, tCFS / VAS | −1.1 / −19.2 | −0.7 / −22.0 |
| OPUS-3 eye-dryness TE at day 14 / day 84 | 7.85 / 7.16 | 6.6 / 6.7 |
| Cequa ≥10 mm Schirmer, vehicle vs CsA 0.09 % | 9.2 % vs 16.6 % | 7.4 % vs 14.9 % |
| ONSET-2 ≥10 mm Schirmer, vehicle vs varenicline | 27.8 % vs 47–49 % | 27.3 % vs 45.5 % |
| Takamura 2012 diquafosol − hyaluronate tCFS | −0.03 | −0.46 |
| DREAM placebo OSDI change at 12 mo | −12.5 | −12.3 |
| **Miss:** Cequa symptom separation | none | +10 VAS (structural; see report §3.3) |

## 7. Caveats

* Continuous endpoints use one representative patient per trial. Only Schirmer responder rates use a virtual population.
* Regression to the mean is folded into the vehicle and expectation parameters.
* Tissue absorption fractions, tissue half-lives and most EC50s are assumptions, constrained only through trial effect sizes.
* Symptoms come from a single saturating drive, so instrument differences are not represented. The CsA symptom effect is an upper bound.
* Punctal plugs, autologous serum, IPL and omega-3 (null in DREAM) are on the map but not in the ODEs.
* For research and education only, not for clinical decisions.

## 8. License

Inherits the repository [LICENSE](../LICENSE).
