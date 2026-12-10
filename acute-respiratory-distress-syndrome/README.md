# Acute Respiratory Distress Syndrome (ARDS) — QSP Model
# 급성 호흡곤란 증후군 QSP 모델

> Quantitative Systems Pharmacology model of ARDS in which **the treatment is
> part of the disease**. A direct or indirect insult breaks both sides of the
> alveolar–capillary barrier; protein-rich oedema floods and de-recruits alveoli;
> the aerated lung shrinks to a **"baby lung"** of 20–35% of the parenchyma — and
> every subsequent breath the ventilator delivers goes into *that* lung. The same
> tidal volume that is harmless in a normal lung becomes a strain of 1.5–2.0, and
> the resulting **ventilator-induced lung injury feeds back into the inflammation
> as biotrauma**. Closing that loop is the point of this model, and it is why the
> interventions with the largest mortality effects here (tidal volume, prone
> position, ECMO) change nothing about the biology at all.

| Deliverable | File |
|---|---|
| 🗺️ Mechanistic map (DOT) | [`ards_qsp_model.dot`](ards_qsp_model.dot) |
| 🖼️ Map (SVG, full detail) | [`ards_qsp_model.svg`](ards_qsp_model.svg) |
| 🖼️ Map (PNG)              | [`ards_qsp_model.png`](ards_qsp_model.png) |
| ⚙️ mrgsolve ODE model     | [`ards_mrgsolve_model.R`](ards_mrgsolve_model.R) |
| 📊 Shiny dashboard        | [`ards_shiny_app.R`](ards_shiny_app.R) |
| 📚 References             | [`ards_references.md`](ards_references.md) |
| ✅ Validation report      | [`ards_validation_report.md`](ards_validation_report.md) · [`ards_calibration.csv`](ards_calibration.csv) |

**Scale (v2.0, validated 2026-12-10):** 229 nodes · 18 clusters · 435 edges in the map ·
38 ODE states · 16 prebuilt scenarios · 41 calibration/validation targets (35 within range) ·
9 dashboard tabs · 122 references (all PMIDs verified).

---

## 1. Disease in one paragraph

ARDS is not a disease of one organ compartment but a **barrier failure with a
mechanical consequence**. Pneumonia, aspiration, contusion (direct, epithelial-
first) or extrapulmonary sepsis, pancreatitis, trauma, TRALI (indirect,
endothelial-first) release PAMPs and DAMPs that drive TLR4/MyD88→NF-κB and the
NLRP3 inflammasome. IL-8 pulls neutrophils into the alveolus, where elastase,
MPO, NETs and oxidants cleave the tight junctions of the epithelium and the
VE-cadherin junctions of the endothelium; Ang-2 released from Weibel–Palade
bodies antagonises the Tie2 quiescence signal and the glycocalyx is shed. The
barrier becomes permeable, so protein-rich fluid floods the alveolus — and it
stays there, because alveolar fluid clearance depends on the very ENaC and
Na⁺/K⁺-ATPase of the AT2 cells that are being destroyed (AFC <3%/h predicts
death). Flooded and surfactant-depleted alveoli collapse; the aerated
parenchyma shrinks; shunt through that non-aerated lung produces refractory
hypoxaemia while capillary microthrombosis, driven by tissue factor and PAI-1,
produces dead space. Then the ventilator arrives: the same set tidal volume now
lands in a fraction of the lung, driving pressure and mechanical power rise for
free, and volu-/atelec-/ergotrauma generate biotrauma that re-enters NF-κB.
After roughly a week the disease forks — αvβ6-activated TGF-β1 and collagen
toward fibroproliferation and ventilator dependence, or efferocytosis by M2
macrophages, pro-resolving lipid mediators and AT2→AT1 transdifferentiation
toward resolution.

한국어 요약: ARDS는 폐포 상피와 폐 모세혈관 내피가 동시에 무너져 단백질이 풍부한
폐부종이 폐포를 채우고, 남은 환기 가능한 폐("baby lung")가 전체의 20–35%로 줄어드는
질환입니다. 여기에 인공호흡기가 같은 일회호흡량을 계속 넣으면 구동압·변형·기계적
파워가 저절로 올라가 인공호흡기 유발 폐손상(VILI)이 발생하고, 그 기계적 에너지가
biotrauma로 다시 염증 회로에 되먹임됩니다. 이 되먹임 고리를 닫는 것이 본 모델의
핵심이며, 실제로 사망률을 가장 크게 낮춘 중재(일회호흡량 감소, 복와위, ECMO)가
모두 "약이 아닌" 이유이기도 합니다.

---

## 2. Mechanistic map — 18 clusters

[![ARDS QSP map](ards_qsp_model.png)](ards_qsp_model.svg)

| # | Cluster | What it carries |
|---|---|---|
| 1 | Precipitating insult | direct vs indirect aetiologies, PAMPs/DAMPs, host susceptibility |
| 2 | Alveolar epithelium | AT1/AT2, tight junctions, ENaC/Na-K-ATPase, AFC, surfactant, SP-D/RAGE |
| 3 | Endothelium & glycocalyx | VE-cadherin, RhoA/Rac1-S1P, Ang-1/Tie2 vs Ang-2, syndecan-1 shedding |
| 4 | Innate immunity | TLR4/MyD88, NLRP3-caspase-1-GSDMD, neutrophil influx, NETs, ROS, M1/M2 |
| 5 | Cytokine network | TNF-α, IL-1β, IL-6, IL-8, IL-10, IL-1RA, JAK-STAT hub |
| 6 | Alveolar coagulopathy | tissue factor, thrombin, fibrin, PAI-1, microthrombi, dead space |
| 7 | Alveolar flooding | Starling forces, Pcap, EVLW, BAL/plasma protein ratio, lymphatics |
| 8 | Respiratory mechanics | baby lung, compliance, **driving pressure**, strain, **mechanical power**, P-SILI |
| 9 | VILI | volu-/baro-/atelec-/ergotrauma → mechanotransduction → **biotrauma** |
| 10 | Gas exchange | shunt, HPV, PaO2/FiO2, dead-space fraction, oxygenation index |
| 11 | Pulmonary circulation & RV | PVR, acute cor pulmonale, RV dilatation, cardiac output |
| 12 | Late-phase fork | TGF-β/collagen fibroproliferation **vs** efferocytosis/SPM/Treg resolution |
| 13 | Organ crosstalk | systemic spillover, AKI, ICU-acquired weakness, secondary infection, SOFA |
| 14 | Subphenotypes | hyper- vs hypo-inflammatory latent classes and treatment-effect heterogeneity |
| 15 | Pharmacotherapy | corticosteroids, NMBA, iNO, tocilizumab, baricitinib, diuretics, failed agents |
| 16 | Non-pharmacological | LTVV, PEEP, recruitment, prone, conservative fluids, VV-ECMO, ABCDEF |
| 17 | Clinical endpoints | Berlin class, Murray score, ventilator-free days, mortality, PICS |
| 18 | v2 ODE model & legend | the 38 ODE states by block, linked to their map nodes; → increases, ⊣ inhibits |

Inhibitory edges use tee arrowheads (⊣); 72 edges were converted at the v2 validation.

Failed and harmful interventions are drawn in the map in red (sivelestat,
salbutamol, adult surfactant, aggressive recruitment manoeuvres) because a model
that only contains what worked cannot explain why so much of ARDS pharmacology
did not.

---

## 3. The mrgsolve model (v2.0)

`ards_mrgsolve_model.R` — an R file holding the mrgsolve code (`ards_code`) and the
helpers `ards_load()`, `ards_run()`, `ards_scenario()`, `ards_vpop()`,
`ards_run_pop()` and `ards_validate()`. 38 ODE states, time in **hours**, default
horizon **672 h (28 days)**; mrgsolve 2.0.1.

| Block | States |
|---|---|
| PK / effect (8) | `DEX`, `MPRED`, `GRE` (glucocorticoid genomic effect), `CIS`, `NMB`, `VDIL` (inhaled vasodilator effect site), `TCZ`, `FUR` |
| Injury cascade (13) | `PATH`, `DAMP`, `NFKB`, `TNF`, `IL1B`, `IL6`, `IL8`, `IL10`, `NEUTA`, `NETS`, `ROS`, `M1`, `M2` |
| Barrier (7) | `EPI`, `AT2P`, `SURF`, `ENDO`, `ANG2`, `PAI1`, `FIBA` |
| Physiology (3) | `EVLW`, `FLUID`, `VILI` |
| Late phase (2) | `TGFB`, `COLL` |
| Systemic (5) | `SOFA`, `HAZ`, `WEAK`, `GLU`, `VFD` |

The algebraic respiratory-physiology layer `ARDS_PHYSIO(...)` is a macro with
explicit arguments, expanded in `$MAIN` (at the presenting state), `$ODE` and
`$TABLE`, so the mechanics used to solve the presenting patient, to integrate and
to report are the same code. Order: lung water + surfactant + PEEP → aerated
fraction → compliance (`CRS0 · aer^0.7`) → driving pressure → spontaneous effort
(P-SILI) and reverse triggering under deep sedation → delivered tidal volume →
strain and mechanical power → shunt and dead space → PaO₂/FiO₂, PaCO₂ → PVR, RV
load → alveolar fluid clearance and Starling filtration.

### Presenting state solved, then held exactly stationary

`$MAIN` inverts the gas exchange so the presenting PaO₂/FiO₂ is reproduced exactly
(checked at 60, 100, 150 and 250 mmHg), solves the barrier integrities that hold
the implied lung water, and then back-calculates per-patient production
constants and injury/repair scale factors so that **every** biological state is
stationary at t = 0 for the presenting insult. With the insult frozen and no
ventilator injury, the maximum relative drift of 21 disease states over 10 days
is 6×10⁻¹⁰. Patients improve because the insult is cleared, and worsen because
the ventilator adds injury to a shrunken lung.

### Hazard

`dHAZ/dt = H0·AGE_RISK·[(B_0 + B_SOFA·SOFA/8) + (1 − wean)·(lung terms)]`. The
systemic part (comorbidity, non-pulmonary organ failure) continues after
extubation; the ventilated-lung part (hypoxaemia, driving pressure, mechanical
power, dead space, VILI, collagen, secondary infection, being ventilated) stops
when the ARDSNet weaning criteria are met. 28-day mortality is `1 − exp(−HAZ)`.

---

## 4. Validation against the trial literature

Each trial is reproduced with a 300-patient virtual population drawn to its
inclusion criteria (PaO₂/FiO₂, 30 % hyperinflammatory, insult size and clearance,
recruitability, baseline risk). Full table: [`ards_calibration.csv`](ards_calibration.csv);
details and misses: [`ards_validation_report.md`](ards_validation_report.md).

| Trial / source | Target | Model | Published |
|---|---|---|---|
| ARMA (cal) | Mortality 12 vs 6 mL/kg | 42.5 / 32.7 % | 39.8 / 31.0 % |
| ARMA | VFD gain with 6 mL/kg | +2.6 d | +2 d |
| ARMA mechanics (cal) | Plateau 6 / 12 mL/kg | 24.9 / 33.9 cmH₂O | 25 / 33 |
| Calfee 2014 (cal) | Hyper / hypo class mortality | 42.3 / 28.6 % | 44 / 23 % |
| Berlin (cal) | Mild / moderate / severe | 19.8 / 26.4 / 47.5 % | 27 / 32 / 45 % |
| PROSEVA | Supine / prone | 35.8 / 27.7 % | 32.8 / **16.0 %** |
| Munshi 2017 (cal) | Prone RR | 0.77 | 0.74 (0.56–0.99) |
| ACURASYS | Cisatracurium − control | **−0.8 points** | −9.6 points |
| ROSE | Cisatracurium + deep sedation − light sedation | −0.9 points | −0.3 points |
| DEXA-ARDS | Dexamethasone − control | **−3.4 points**, VFD +2.2 | −15.3 points, VFD +4.8 |
| Chaudhuri 2021 (cal) | Corticosteroid RR | 0.88 | 0.82 (0.72–0.95) |
| FACTT | Conservative − liberal: VFD / mortality | +2.1 d / −2.1 points | +2.5 d / −2.9 points (NS) |
| Taylor 2004 | iNO: PaO₂/FiO₂ rise / mortality | +13 % / −1.4 points | +20 % / +3 points (NS) |
| EOLIA | Conventional / ECMO | 47.4 / 41.0 % | 46 / 35 % |
| LaSRS | Methylprednisolone from day 14 | **−1.2 points** | harm |

The model reproduces the ventilator results (ARMA, Berlin gradient, phenotype
gap, the null iNO and conservative-fluid mortality effects, EOLIA, and ROSE). Its
prone and corticosteroid effects match the meta-analyses but are about half of
PROSEVA and DEXA-ARDS. It does **not** reproduce the ACURASYS benefit (the
neuromuscular blocker only removes effort and reverse triggering, so it is neutral
in both ACURASYS and ROSE) or the LaSRS late-steroid harm (ICU-acquired weakness
does not gate weaning; making it do so removed the steroid benefit first).

---

## 5. Modelling choices worth arguing about

- **Three partly redundant mechanical exposures.** VILI is driven by strain,
  driving pressure *and* mechanical power, because no one of them explains the
  data alone: ARMA separates on tidal volume, Amato's mediation analysis on
  driving pressure, the observational literature on J/min. A model with only one
  cannot reproduce all three findings.
- **Two feedbacks in the fluid block, without which it is meaningless.**
  Pressure natriuresis (urine output rises with positive balance) and a volume
  gate on the diuretic response. Without them a fixed intake or a standing
  furosemide order integrates for 28 days into a balance no patient ever has,
  and the capillary-pressure term then dominates the lung water. With them the
  liberal arm sits at +4.8 L at day 7 (FACTT liberal: +7.0 L) and the
  conservative arm at −1.5 L (FACTT: ≈ −0.1 L).
- **Saturating injury.** Every injury intensity is Michaelis–Menten in its
  driver. Without saturation the epithelium→DAMP→NF-κB→IL-8→neutrophil→NET→
  epithelium loop has a gain above 1 and the model runs away — which is a real
  property of the biology being modelled, not a numerical artefact, and is worth
  noticing: ARDS resolves only because repair outcompetes a *bounded* injury.
- **Weaning readiness is judged at a weaning setting.** The gate uses the
  driving pressure a 6 mL/kg breath *would* generate against the current
  compliance, not the driving pressure of whatever the patient is on. Otherwise
  a patient left on 12 mL/kg is scored as unweanable forever.
- **On ECMO, decannulation depends on the native lung.** The reported arterial
  PaO₂/FiO₂ includes the circuit's work, so the weaning gate uses the
  ventilator-only oxygenation.
- **IL-6 measured ≠ IL-6 signalling.** Tocilizumab raises the assay while
  lowering the biology; the model reports both, deliberately.

---

## 6. Running it

```r
source("ards_mrgsolve_model.R")          # from this directory
mod <- ards_load()

# reference patient (PF 135), lung-protective ventilation, DEXA-ARDS dexamethasone
out <- ards_run(mod, ARDS_VENT$ltvv, reg = list(dexa = TRUE))

# one of the 16 prebuilt scenarios
s05 <- ards_scenario(mod, "S05")         # PF 100, prone 16 h/day

# full calibration / validation (writes ards_calibration.csv, ~10 s)
ards_validate(mod)
```

`Rscript ards_mrgsolve_model.R` runs `ards_validate()`. Parameters are merged
with `modifyList()` (v1 used `c()`, which silently kept the first of two
duplicate names and dropped every override).

| Intervention | Parameters / regimen |
|---|---|
| Lung-protective ventilation | `ARDS_VENT$ltvv` (`VT_KG = 6, PEEP = 12, RR = 28`) |
| Conventional 1990s | `ARDS_VENT$conv` (`VT_KG = 12, PEEP = 8, RR = 16`) |
| Prone | `PRONE_H = 16` |
| Deep / light sedation; deep sedation for 48 h | `SEDATION = 0.9` / `0.35`; `SED_DEEP_H = 48` |
| Conservative fluids | `FLUID_IN = 60` + `reg = list(fur = TRUE)` |
| VV-ECMO | `ECMO = 1` |
| Inhaled NO / epoprostenol | `NO_PPM = 5` |
| Drugs | `reg = list(dexa, dex6, mp = start_h, cis = hours, tcz, fur)` |

```r
shiny::runApp("ards_shiny_app.R")        # 9 tabs; sources the model file
```

---

## 7. Shiny dashboard — 9 tabs

1. **Patient & phenotype** — the solved presenting state, Berlin class, barrier trajectories
2. **Ventilator & mechanics** — compliance, driving pressure, plateau, strain, mechanical power, the VILI loop
3. **Gas exchange** — PaO₂/FiO₂ (arterial and ventilator-only), shunt, dead space, PaCO₂, pH
4. **Lung water & barrier** — EVLW, permeability, alveolar fluid clearance, fluid balance
5. **Inflammation & biomarkers** — cytokines (log scale), neutrophils/NETs/ROS, M1↔M2, Ang-2, PAI-1
6. **Drug PK/PD** — glucocorticoid effect, NMB depth vs effort, tocilizumab, glucose and weakness
7. **Clinical endpoints** — mortality, ventilator-free days, SOFA, Murray score, right heart
8. **Scenario comparison** — up to ten arms in the *same* virtual patient, with an endpoint table
9. **Validation** — the calibration table from `ards_validate()`

---

## 8. Limitations

- Ventilator settings are held fixed unless changed by the user; the model does
  not implement an automatic PEEP/FiO₂ table or a weaning protocol, so the
  recovery-phase settings of a real ICU are not simulated.
- Gas exchange uses a calibrated empirical shunt→PaO₂/FiO₂ mapping rather than a
  full oxyhaemoglobin dissociation inversion. It is anchored to Riley shunt
  analyses and reproduces the Berlin thresholds, but it is not a blood-gas
  simulator and should not be used to predict an individual arterial gas.
- Trial validation uses simple virtual populations (uniform/normal draws of
  presenting PaO₂/FiO₂, class, insult, recruitability and baseline risk), not
  fitted inter-individual variability; the dashboard simulates one patient.
- Six of 41 targets are missed (ACURASYS, LaSRS, the absolute PROSEVA and
  DEXA-ARDS effects, DEXA-ARDS VFD, Berlin mild mortality by 0.2 points); see the
  validation report.
- The hazard model is a proportional accrual of risk factors calibrated to
  trial-level mortality, not a validated individual prediction score. It must
  not be used for prognostication.
- Fibroproliferation is represented by a single collagen pool; the model does
  not distinguish the radiological patterns or the long-term DLCO trajectory.

> ⚠️ **Educational and research use only.** This model has not been
> independently validated or certified and must not be used for clinical
> decision-making, prescribing, or regulatory submission.
