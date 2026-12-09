# Achondroplasia (연골무형성증) — QSP Disease Model

> **Achondroplasia (ACH)** is the most common form of disproportionate short
> stature, caused by a **gain-of-function mutation in FGFR3** (G380R in the
> transmembrane domain, ~97% of cases). Constitutive FGFR3 dimerization
> hyperactivates the downstream **RAS-RAF-MEK-ERK (MAPK)** cascade in the
> growth-plate, which is a *negative* regulator of chondrocyte proliferation
> and hypertrophic differentiation — so the mutation suppresses endochondral
> bone growth, producing rhizomelic limb shortening, foramen magnum stenosis,
> spinal stenosis, and characteristic craniofacial features.

The model captures: **FGFR3 G380R** → ligand-independent constitutive
dimerization → RAS-RAF-MEK-**ERK**/STAT1 hyperactivation → growth-plate
chondrocyte cell-cycle arrest (p21^CIP1) + disorganized columns + blunted
hypertrophic differentiation → **growth-plate height ↓** → rhizomelic short
stature, premature cranial-base synchondrosis fusion (**foramen magnum
stenosis**, cervicomedullary compression), short pedicles (**spinal
stenosis**), midface hypoplasia (Eustachian dysfunction → **otitis media**,
**OSA**). The **CNP-NPR2-cGMP-PKGII** axis physiologically counter-regulates
FGFR3-MAPK signaling in the growth plate — this is the molecular target of
**vosoritide** (CNP analog) and **TransCon CNP/navepegritide**; **infigratinib**
instead blocks the FGFR3 kinase domain directly.

---

## Deliverables

| File | Purpose |
|------|---------|
| `acdp_qsp_model.dot` / `.svg` / `.png` | Graphviz mechanistic map — 16 clusters + legend, 169 biology/state nodes |
| `acdp_mrgsolve_model.R` | **v2** 21-ODE mrgsolve model (hours), 10 scenarios, virtual-trial replay, calibration printout |
| `acdp_shiny_app.R` | 8-tab Shiny dashboard that sources the model file |
| `acdp_references.md` | 62 PubMed citations, all verified (2026-12-09) |
| `acdp_validation_report.md` | Validation report: v1 defects, v2 changes, calibration results, limits |

> **Validated 2026-12-09** (v1 → v2). See [acdp_validation_report.md](acdp_validation_report.md).

---

## Mechanistic Map — Cluster Index

1. **Genetics & etiology** — FGFR3 4p16.3, G380R (~97%), de novo (~80%, paternal age), autosomal dominant, homozygous ACH (lethal), HCH↔ACH↔TD spectrum
2. **FGFR3 receptor signaling** — ligand-independent constitutive dimerization, autophosphorylation, FRS2-RAS-RAF1-MEK-ERK, STAT1, PI3K-AKT, blunted SOCS3 feedback
3. **Growth-plate chondrocyte biology** — resting/proliferative/prehypertrophic/hypertrophic zones, p21^CIP1 cell-cycle arrest, SOX9/RUNX2, PTHrP-Ihh feedback, column disorganization
4. **CNP-NPR2 counter-regulatory axis (drug target)** — CNP-NPR-B-cGMP-PKGII-RAF1 inhibitory phosphorylation; NPR-C/neprilysin clearance; vosoritide binds NPR-B
5. **Craniofacial & skull base** — cranial-base synchondroses, premature fusion, foramen magnum stenosis, midface hypoplasia, jugular foramen/venous outflow, ICP, ventriculomegaly
6. **Spine** — short pedicles, spinal canal narrowing, thoracolumbar kyphosis (infancy), lumbar lordosis, progressive adult spinal stenosis, neurogenic claudication
7. **Neurologic complications** — cervicomedullary compression, hydrocephalus, syringomyelia, central sleep apnea, hyperreflexia, sudden-infant-death risk, motor delay
8. **ENT / respiratory** — Eustachian tube dysfunction, recurrent otitis media, conductive hearing loss, adenotonsillar hypertrophy, OSA/AHI, restrictive lung disease
9. **Orthopedic / limb** — rhizomelic shortening, trident hand, genu varum, fibular overgrowth, joint laxity, osteotomy, limb lengthening, adult height (~124-131 cm)
10. **Metabolic / systemic comorbidities** — reduced mobility, obesity risk, cardiometabolic risk, chronic pain, QoL, psychosocial impact, life expectancy
11. **Drug PK** — vosoritide (SC QD), TransCon CNP/navepegritide (SC QW sustained release), infigratinib (PO QD, CYP3A4), growth hormone, adherence/immunogenicity
12. **Drug PD** — NPR-B occupancy → cGMP → pERK inhibition → chondrocyte rescue → growth-plate rescue; direct FGFR3 kinase inhibition; off-target FGFR1 (hyperphosphatemia); CNP vasodilation/reflex tachycardia
13. **Clinical endpoints** — annualized growth velocity (AGV), height Z-score, upper/lower ratio, foramen magnum area, spinal canal Z, BMI-Z, motor milestones, sleep AHI, otitis frequency, PROMs
14. **Surgical / interventional** — foramen magnum decompression, spinal decompression/fusion, adenotonsillectomy, ear tubes, limb osteotomy/lengthening, AAP-guideline age-specific monitoring
15. **Safety / adverse events** — injection-site reactions, transient hypotension, vomiting, ear pain, corneal deposits/nail toxicity (FGFR-TKI class), growth-plate & long-term safety surveillance
16. **mrgsolve v2 ODE states** — each of the 21 compartments linked (dotted) to the biology it represents; legend for activation / inhibition (red tee) / state mapping

---

## mrgsolve Model (v2)

Time unit is **hours**; age = AGE0 + time/8766. All states start at their untreated steady state.

**PK (9):** VOS_SC, VOS_C (vosoritide; CL/F 3.26 L/h/kg, V/F 2.19 L/kg, ka 8.4/h) · TC_SC, TC_P, CNP_F (navepegritide prodrug → released CNP-38) · INF_GUT, INF_C (infigratinib; adult CL/F 33 L/h, V/F 1600 L, allometric) · GH_SC, GH_C (somatropin)

**PD / clinical (12):** IGF1, GHDES · PKG (NPR-B → cGMP/PKGII) · PERK · DPROL → DHYP (growth-plate deficits) · UCGMP · MAP · PHOS · HT, SH (standing and sitting height) · FMD (foramen magnum, illustrative)

Growth: `AGV = AGV_ACH(age) + GAIN(age) × (1 − DHYP) + GH term`. AGV_ACH was fitted to ACH growth references (adult ≈ 127.5 cm, sex-averaged) and placebo-arm AGVs; GAIN rises with age so that one CNP mechanism reproduces the infant (+0.92), ApproaCH (+1.49) and phase 3 (+1.57 cm/y) results.

### Treatment scenarios (10, age 8 y, 1 y)
| # | Scenario | Model AGV (cm/y) |
|---|---|---|
| 1 | Untreated | 3.95 |
| 2 | Vosoritide 15 µg/kg SC QD | 5.51 |
| 3–5 | Vosoritide 2.5 / 7.5 / 30 µg/kg | 4.54 / 5.28 / 5.59 |
| 6 | Navepegritide 100 µg/kg SC QW | 5.52 |
| 7–8 | Infigratinib 0.25 / 0.128 mg/kg PO QD | 5.56 / 5.29 |
| 9 | Somatropin 0.05 mg/kg SC QD (waning after year 1) | 6.95 |
| 10 | Vosoritide 15 µg/kg, 60 % adherence | 4.95 |

### Calibration (virtual-trial replays, n = 60 per arm)
| Source | Observed | Model |
|---|---|---|
| Vosoritide phase 3 (Savarirayan 2020) | ΔAGV +1.57 [1.22, 1.93]; Δz +0.28 | +1.63; +0.27 |
| Vosoritide infants (Savarirayan 2024) | ΔAGV +0.92 [0.24, 1.59]; Δz +0.25–0.30 | +0.92; +0.23 |
| Navepegritide ApproaCH (Savarirayan 2026) | ΔAGV +1.49 [1.05, 1.93] | +1.49 |
| Infigratinib PROPEL 3 (Savarirayan 2026) | ΔAHV +1.74 [1.31, 2.17]; Δz +0.32; ΔU/L −0.02 | +1.61; +0.28; −0.02 |
| Vosoritide PK (Chan 2022) | Cmax 4.75–5.8 ng/mL, Tmax 15 min, AUC 4.6 ng·h/mL | 4.7, 15 min, 4.6 |
| Somatropin (Miccoli 2016) | +1.0 SDS over 2 y, then flat | +0.78 over 2 y, waning |

## Usage

```bash
Rscript acdp_mrgsolve_model.R          # compiles, runs all checks and prints calibration
dot -Tsvg acdp_qsp_model.dot -o acdp_qsp_model.svg
dot -Tpng -Gdpi=150 acdp_qsp_model.dot -o acdp_qsp_model.png
```

```r
ACDP_NO_RUN <- TRUE; source("acdp_mrgsolve_model.R")
o <- acdp_sim("vos", 15, age0 = 6, years = 2)      # drug: none/vos/tcnp/inf/gh
agv_between(o, 0, 1)
shiny::runApp("acdp_shiny_app.R")
```

---

## Disease-specific quick-reference (Korean / English)

| 한국어 | English |
|---|---|
| 연골무형성증 | Achondroplasia (ACH) |
| 섬유아세포성장인자수용체 3 | Fibroblast growth factor receptor 3 (FGFR3) |
| 성장판 | Growth plate |
| 근위지 단축 | Rhizomelic shortening |
| 대후두공 협착 | Foramen magnum stenosis |
| 척추관 협착 | Spinal stenosis |
| C형 나트륨이용성 펩타이드 | C-type natriuretic peptide (CNP) |
| 연간 성장 속도 | Annualized growth velocity (AGV) |
| 폐쇄성 수면무호흡 | Obstructive sleep apnea (OSA) |
| 재발성 중이염 | Recurrent otitis media |

---

*Built by Claude Code Routine on 2026-07-01; validated and rewritten (v2) on 2026-12-09. Part of the QSP Disease Model
Library. See root [README.md](../README.md) for the full model gallery.*
