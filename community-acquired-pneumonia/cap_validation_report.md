# CAP QSP 모델 검증 보고서 (Validation Report) — v1 → v2

| | |
|---|---|
| **Date (UTC)** | 2026-12-16 |
| **Model** | Community-Acquired Pneumonia, pneumococcal archetype (`community-acquired-pneumonia/`) |
| **Validated by** | Claude Code Routine · `claude-opus-5-5` (Claude Opus 5.5) |
| **Verdict** | **FAIL → PASS (v2 rebuild, one miss recorded)** |
| **Checks** | 84 / 85 pass (`cap_validation_suite.R`, results in `cap_validation_results.csv`) |
| **References** | 71 / 71 PMIDs verified against PubMed E-utilities (`scripts/validate_refs.py`) |
| **Shiny** | 28 / 28 outputs render in `shiny::testServer`; all 8 tabs loaded and screenshotted in headless Chromium, 0 page errors |
| **Map** | redrawn from the v2 ODEs — 189 nodes, 16 clusters, 236 edges, SVG + 150 dpi PNG |

---

## 1. What the validation found in v1

v1 compiled and ran. It was nonetheless not a model of pneumonia. Seven defects,
in roughly descending order of severity:

### 1.1 There was no healthy state — the model made pneumonia out of nothing

Setting `B0 = 0` (no bacteria at all) and simulating 14 days produced
**full-blown disease**:

| | t = 0 | t = 336 h, B0 = 0 |
|---|---|---|
| IL-6 | 0 pg/mL | **766 pg/mL** |
| IL-8 | 0 | **341** |
| Lung neutrophils | 1 | **56** |
| Oedema fraction | 0.11 | **0.58** |
| SpO₂ | 93.9 % | **24.2 %** |
| Surfactant function | 1.00 | **0.33** |

The cause was in the cytokine source term:

```c
double src = (STIM*AM + FNEUT_CYT*NL/10.0) * AMP * GC_ANTI * MAC_ANTI;
```

`STIM` is the PAMP signal, but `FNEUT_CYT*NL/10.0` was **added** to it rather
than multiplying it. With `NL_0 = 1` that term is 0.035 even with zero PAMP, and
it closes a loop TNF → IL-8 → neutrophil influx → more TNF that runs away on its
own. The model's baseline was not an equilibrium of any kind: nine states were
initialised at zero while their ODEs had no zero there, and `LACT_0` was never
set at all (lactate started at 0 mmol/L and climbed to 2.8).

### 1.2 Phagocytic killing had the wrong functional form

```c
double phagcap = (KPHAG_AM*AM + KPHAG_N*NL) * ... ;   // units 1/h
double hostkill_e = phagcap * be / (be + KM_PHAG);
```

`phagcap` was in 1/h, so the **per-capita** kill rate was `phagcap/(be + KM_PHAG)`
— 0.085 / 2×10⁷ = 4×10⁻⁹ /h at low burden. Phagocytes were therefore *least*
effective when there were fewest bacteria to kill, which is the opposite of
phagocyte biology. The consequence is visible in the untreated arm: the burden
rose to 10^8.8 CFU/mL and **stayed there permanently** (8.82 at day 7, 8.82 at
day 14, 8.82 at day 30). There was no crisis, no resolution and no survivor
trajectory, although the model header claimed to reproduce "the pre-antibiotic-era
pneumococcal crisis at ~day 7-9 in survivors".

### 1.3 A lung full of bacteria generated no PAMP

PAMP release was proportional to `grow_pos(grow)` only. At carrying capacity
logistic growth is ≈ 0, so an untreated patient at 10^8.8 CFU/mL produced a
PAMP pool of **5.6×10⁻⁴ au** and a procalcitonin of **0.08 ng/mL** — a normal
value in a maximally infected lung.

### 1.4 The lysis term was ~10⁹× too large (a units error)

```c
double lysis_release = (YLYS_BL*kbl + YLYS_FQ*klvx + YLYS_MAC*kazi) * be;
```

Every other PAMP source carried a per-CFU yield (`YLIVE` 2×10⁻⁸ au/CFU/h,
`YHOST` 3×10⁻⁸ au/CFU). The lysis term carried none, so it was a raw CFU count.
After the first ceftriaxone dose the PAMP pool went from 11.7 to
**5.1×10⁸ au** and stayed above 10⁵ for a week, which is why fever never broke
in any treated arm and why "time to clinical stability" was 10.4 days.

### 1.5 CRP was structurally capped at 26 mg/L

`KS_CRP/KD_CRP = 0.95/0.0365 = 26 mg/L` is the maximum CRP the ODE can reach.
Admission CRP in CAP is 100–300 mg/L. The reference file's own anchor
(refs 47–49) could not be met by the equation as written.

### 1.6 Treatment was lethal and relapse was universal

Every antibiotic arm returned to 10^8.8 CFU/mL by day 14, so:

| arm | 28-day mortality (v1) |
|---|---|
| untreated | 65.9 % |
| ceftriaxone 8 days | **81.7 %** |
| ceftriaxone 5 days | **89.1 %** |
| ceftriaxone + azithromycin | 63.6 % |
| severe + hydrocortisone (CAPE-COD) | 47.7 % vs 48.5 % without |

Antibiotics made the modelled patient worse, the CAPE-COD separation was
0.8 points on a trial that showed 11.9 % → 6.2 %, and the scenario file's claim
that "stopping at day 5 is safe" was contradicted by its own output.

### 1.7 Other defects

* Cytokines ran an order of magnitude high (IL-6 2,900 pg/mL in ward CAP).
* Oedema fraction reached 0.97 — whole-lung consolidation — in a CURB-65 2 patient,
  and SpO₂ sat at 10–24 % for days with no death and no oxygen.
* `fT>MIC` was divided by *elapsed simulation time* rather than time on therapy,
  so an uninterruptedly-above-MIC ceftriaxone regimen reported 58 %.
* `pow(negative, 2.6)` on a trace-negative concentration produced `NaN` rows that
  silently poisoned every capture from then on (seen in the levofloxacin and
  amoxicillin arms).
* `rate`/`addl` dosing was fine, but the Shiny app called
  `mread_cache("cap_mrgsolve_model", project=".")` **without the `.R` extension**,
  so mrgsolve looked for `cap_mrgsolve_model.cpp` and the app could never load
  the model at all.
* There was no severity axis: "ward" and "severe" differed only in `SEV0`, which
  scales the inoculum — and both saturate at carrying capacity within a day.

---

## 2. What v2 is

v2 keeps v1's three good structural ideas and rebuilds everything that carried
them. 41 ODE states, hours, horizon 30 days.

### 2.1 The clock starts at inoculation, not at admission

t = 0 is micro-aspiration into a lung that is in **exact** steady state. Symptoms,
fever and consolidation then develop on their own; `TPRES` (72 h) is presentation,
and antibiotics start at `TPRES` + door-to-needle. Every readout is also reported
on a presentation-relative clock (`Day_from_presentation`). Mortality hazard is
counted only after presentation, as every trial counts it.

Verified: with `B0 = 0` the maximum relative drift of 19 reported quantities over
30 days is **0** (exactly, to double precision).

### 2.2 Phagocytic killing is a saturable rate, and the host can win

```c
double VPHAG = (KPHAG_AM*AM*AMcomp*amsupp + KPHAG_N*NL) * opson * il10sup * GC_PHAG;  // CFU/mL/h
double hostkill_e = VPHAG * be / (be + KM_PHAG);
```

Per-capita killing `VPHAG/(be + KM_PHAG)` is now **maximal at low burden**. This
creates an inoculum tipping point: with a competent alveolar macrophage
(`AMFUN = 1`) a 10⁵ CFU/mL inoculum is cleared with CRP never leaving 3 mg/L and
no fever at all, while the archetypal at-risk patient (`AMFUN = 0.34`: age, COPD,
smoking, influenza) lets the same organism establish.

### 2.3 A new state: the induced opsonic adaptive arm (`ADPT`)

Anti-capsular IgG plus recruited monocytes ramp over 5–9 days and multiply
`VPHAG` by up to `1 + EOPS·ADPT`. This is what reproduces the pre-antibiotic
natural history: the burden plateaus near carrying capacity for ~5 days, the
**crisis** falls on day 6–10, survivors clear by day 10–14. It is also what
prevents relapse after a short course. Setting `ADMAX = 0` abolishes both: the
untreated host never clears (day-20 burden 8.9 log10) and the 5-day course
relapses to 8.9 log10 by day 28. Both are run as falsifiers in the suite.

### 2.4 A real severity axis: `LUNGINV`

The fraction of lung parenchyma seeded (0.12 outpatient · 0.20 lobar/ward ·
0.55 multilobar/severe) caps the consolidated fraction, scales the systemic
inflammatory load and scales bacteraemic translocation. Ward and severe CAP are
now genuinely different diseases in the model rather than two inocula.

### 2.5 Corrected PAMP accounting

```c
double lysis_release = YLYS_CFU * (YLYS_BL*kbl + YLYS_FQ*klvx + YLYS_MAC*kazi) * be;
double pamp_in = (YLIVE*be + YGROW*POS(grow) + YHOST*hostkill_e + lysis_release) * (...);
```

`YLYS_CFU` (4×10⁻⁹ → 1.2×10⁻⁸ au per organism lysed) is the per-CFU yield v1
omitted; `YLIVE` now acts on **standing biomass** so a static lung full of
bacteria still sheds PAMP. The post-first-dose surge is now a factor of 1.50 and
disappears (1.007) when `YLYS_BL` is set to 0.05 — the mechanism is falsifiable.

### 2.6 Vasopressors are deployed and weaned, not pinned on

In v1 `VASOPRESS = 1` fixed the SOFA cardiovascular point at 3 for the whole
30 days, which both inflated the hazard and erased any intervention effect on
shock. v2 deploys support on the *unsupported* MAP deficit and weans it when
vasoplegia resolves, so hydrocortisone shortens vasopressor use (0.4 days in the
severe arm) exactly as in the trial's secondary endpoints.

### 2.7 Rescaled inflammation and biomarkers

Cytokine production scales were cut ~3.5-fold and every downstream driver
(barrier injury, vasoplegia, fever, lactate, AKI, respiratory rate) rescaled with
them. Every cytokine now enters downstream biology as its **excess over the
healthy baseline**, which is what makes the resting state an exact equilibrium.
CRP ceiling 329 mg/L; PCT driver is `LOAD·PAMP + bacteraemia` with Hill 2.

---

## 3. Calibration result: 84 / 85

Full output: `cap_validation_results.csv`. Suite: `cap_validation_suite.R`
(`Rscript cap_validation_suite.R` from this directory).

| group | pass |
|---|---|
| structure (steady state, tipping point, mass balance, numerics) | 7 / 7 |
| PK (5 drugs, ELF partition, MIC gradient, renal function) | 15 / 15 |
| presentation phenotype (ward / severe / outpatient at admission) | 16 / 16 |
| natural history without antibiotics (+ 1 falsifier) | 10 / 10 |
| antibiotic effectiveness, duration, biomarker kinetics (+ 1 falsifier) | 13 / 13 |
| lysis-coupled PAMP and the macrolide paradox (+ 2 falsifiers) | 6 / 6 |
| corticosteroid, both arms (+ 1 falsifier) | 9 / 10 |
| outcomes (delay, immunosuppression, vaccination, sequelae) | 8 / 8 |

### Headline numbers reproduced

| target | source | model |
|---|---|---|
| ceftriaxone 2 g Cmax / 24-h trough | refs 35, 36 | 280 / 13.8 mg/L |
| ceftriaxone fT>MIC at MIC 0.25 | ref 36 | 96.2 % of time on therapy |
| ... and the MIC gradient (2 / 4 / 8 mg/L) | ref 36 | 39.8 / 18.1 / 5.0 % |
| levofloxacin 750 mg Cmax, free-ELF AUC₂₄/MIC | refs 34, 35 | 8.1 mg/L, 71 |
| azithromycin serum Cmax, day-5 ELF | ref 37 | 0.28 / 1.47 mg/L |
| amoxicillin 1 g PO Cmax | refs 33, 35 | 13.4 mg/L |
| hydrocortisone 200 mg/d Css | refs 39, 42 | 0.46 mg/L |
| admission CRP, ward / severe | refs 47–49 | 135 / 224 mg/L |
| admission PCT, ward / severe | refs 47–49 | 5.7 / 21.7 ng/mL |
| CRP t½ / PCT t½ after sterilisation | refs 47–49 | 19.1 h / 24.0 h |
| severe CAP admission P/F, SOFA | refs 11, 55–57 | 175, 6 |
| untreated crisis, ward / severe | refs 2, 3 | day 9.7 / day 6.1 |
| untreated 28-d mortality, ward / severe | refs 2, 3, 58 | 8.0 % / 74.6 % |
| time to clinical stability, ward / severe | Halm 1998 | 2.1 d / 4.4 d |
| **CAPE-COD control arm 28-d mortality 11.9 %** | Dequin 2023 | **11.8 %** |
| 12-h antibiotic delay, extra mortality | Kumar 2006; Houck 2004 | +6.0 points |
| 5-day course does not relapse; 3-day leaves more persisters | Uranga 2016; Dinh 2021 | reproduced |
| macrolide paradox: benefit kept under ermB resistance | refs 27–32 | 86 % of the benefit kept |
| steroid sign flip with an untreatable isolate | refs 40–43 | 23.8 % → 38.4 % |

### Falsifiers (all 5 behave as the model claims)

| switch | expected | observed |
|---|---|---|
| `ADMAX = 0` (no opsonic arm) | untreated host never clears | day-20 burden 8.91 log10 |
| `ADMAX = 0` | 5-day course relapses | day-28 burden 8.92 log10 |
| `YLYS_BL = 0.05` | post-dose PAMP surge disappears | 1.50 → 1.007 |
| `IMAX_MAC/PLY/MIGM = 0` | a resistant macrolide does nothing | Δmortality 0.00 points |
| `IMAX_GCP = 0` | steroid harm with a resistant isolate disappears | +23.8 → −0.5 points |

---

## 4. The one recorded miss, and two weak spots

### 4.1 MISS — CAPE-COD's mortality benefit is larger than this model's physiology can explain

| | trial (Dequin 2023) | model |
|---|---|---|
| severe CAP, standard care | 11.9 % | **11.8 %** |
| + hydrocortisone 200 mg/d | **6.2 %** | **10.1 %** |
| relative reduction | 48 % | 14 % |

The **direction and every mechanistic secondary endpoint are reproduced**:
hydrocortisone lowers IL-6 (487 → 340 pg/mL at 18 h), lowers day-5 CRP, gains
77 mmHg of PaO₂/FiO₂ by day 5, drops oedema 0.53 → 0.45, weans vasopressors
0.4 days earlier and raises glucose to 7.6 mmol/L. What it cannot do is convert
those into halved mortality. Three candidate explanations, none of which the
model can presently distinguish:

1. The hazard is dominated by the first 24 h after presentation, before the
   effect compartment has equilibrated — the model's steroid is simply late.
2. The adverse arm (`IMAX_GCP`, suppression of opsonophagocytic killing) costs
   several hours of delayed sterilisation even when ceftriaxone is doing the
   killing, and that partially offsets the lung benefit.
3. The trial effect may include components this model does not contain at all
   (relative adrenal insufficiency, reduced intubation through a non-physiological
   route, differential post-ICU care).

A grid search over `HAZ0 · HAZ_SOFA · HAZ_BE · HAZ_PF · HAZ_LACT · IMAX_GCP`
(972 fits, 8 mortality anchors) could not reach 6.2 % without pushing the
untreated-severe arm to 100 % or inverting the ward arm. **The miss is recorded
rather than fitted away.**

### 4.2 Weak spot — promptly treated ward CAP mortality is low

Model 2.0 % vs a published 5–9 % for hospitalised CURB-65 1–2 CAP. The modelled
patient has no comorbidity burden, no aspiration risk and no non-pneumonia cause
of death, and a large share of real 30-day CAP mortality is comorbid rather than
pneumonic. Taken with the untreated ward arm (8.0 %, where pre-antibiotic
all-comers series report ~30 %), the model is best read as describing the
*pneumonia-attributable* hazard of a single-lobe, non-bacteraemic infection,
not the all-cause mortality of an unselected ward cohort.

### 4.3 Weak spot — the bacterial endgame is a cliff

Once the opsonic arm tips the balance, the burden falls from 10^8.6 to below
10^2 within about 24 hours, because per-capita killing accelerates as the burden
drops below `KM_PHAG`. Real sputum and blood clearance is fast but not that
abrupt. Softening it means raising `KM_PHAG`, which destroys the inoculum
tipping point (§2.2); the two cannot both be satisfied with a single Michaelis
constant, and the tipping point was judged the more important behaviour.

---

## 5. Other artefacts checked

* **References** — all 71 PubMed links re-fetched and each title compared with
  the citation: **71/71 correct**, 0 needing attention. The parameter-source
  appendix was updated where v2 changed a value.
* **Shiny** — the model-loading bug (missing `.R`) fixed; the app rebuilt for the
  v2 time axis (doses at `TPRES` + door-to-needle, plots on a presentation-relative
  clock) and for the new severity controls (`LUNGINV`, `AMFUN`). 28/28 outputs
  render under `shiny::testServer`; all 8 tabs loaded in headless Chromium with
  0 page errors; the nine-scenario comparison tab produces the headline contrast
  (identical steroid regimen: 10.1 % with a susceptible isolate, 38.4 % with a
  resistant one).
* **Map** — redrawn from the v2 equations. Two new clusters (induced opsonic
  immunity and the severity axis; the 41-state ODE map), the corrected
  living-biomass PAMP edge and the per-organism lysis-yield edge. 189 nodes,
  16 clusters, 236 edges.

---

## 6. Reproducing this

```bash
cd community-acquired-pneumonia
Rscript cap_validation_suite.R          # 84/85, writes cap_validation_results.csv
python3 ../scripts/validate_refs.py cap_references.md   # 71/71
dot -Tsvg cap_qsp_model.dot -o cap_qsp_model.svg
dot -Tpng -Gdpi=150 cap_qsp_model.dot -o cap_qsp_model.png
R -e 'shiny::runApp("cap_shiny_app.R")'
```

Requires R with `mrgsolve`, `dplyr`, `tidyr`, `ggplot2`, `shiny`,
`shinydashboard`, `DT`, and Graphviz.

---

**Disclaimer.** This model and its validation are for education and research
only. Parameters are literature-derived approximations, not fitted to
patient-level data. Not for clinical decisions, prescribing or regulatory use.
