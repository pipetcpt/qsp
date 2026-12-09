# Achalasia (식도이완불능증) — QSP Disease Model

> **Primary idiopathic achalasia** is an esophageal motility disorder in which
> loss of inhibitory NO/VIP-ergic neurons of the myenteric (Auerbach's) plexus
> causes (i) **failure of lower esophageal sphincter (LES) relaxation** and
> (ii) **aperistalsis of the esophageal body**, leading to dysphagia for solids
> and liquids, regurgitation of undigested food, chest pain, and progressive
> weight loss.

The model captures: HLA-DQA1*0103/DQB1*0603 + putative HSV-1/VZV trigger →
T-cell mediated myenteric ganglionitis → **nNOS/VIP deficit** → cGMP/cAMP
shortage in LES smooth muscle → high resting LES tone (>35 mmHg) + failed
deglutitive relaxation (IRP > 15 mmHg on HRM, Chicago Classification v4.0)
+ esophageal aperistalsis/dilatation/sigmoid evolution → **Eckardt 0–12**,
**TBE**, HRQoL, esophageal cancer risk; treated with **isosorbide dinitrate /
nifedipine / sildenafil / tadalafil / intra-LES botulinum toxin A / pneumatic
dilation / Heller myotomy / POEM**.

---

## Deliverables

> **Validated 2026-12-09 (v2).** The original model did not reproduce any trial (procedures had no
> effect, oesophageal diameter grew 9 cm in 30 days, 47 of 82 references had a wrong or missing PMID). It was rewritten;
> see [`ach_validation_report.md`](ach_validation_report.md) and [`../validation.md`](../validation.md).

| File | Purpose |
|------|---------|
| `ach_qsp_model.dot` / `.svg` / `.png` | Graphviz mechanistic map — **16 clusters, 158 nodes** (incl. a cluster mapping the ODE states) |
| `ach_mrgsolve_model.R` | **24-ODE** mrgsolve model (hours), 11 scenarios, virtual-population trial replays |
| `ach_shiny_app.R` | **8-tab** Shiny dashboard (sources the model file) |
| `ach_references.md` | **87** PubMed citations, all PMIDs verified |
| `ach_validation_report.md` | Validation findings and calibration results |

---

## Mechanistic Map — Cluster Index

1. **Etiology & triggers** — HLA-DQA1*0103/DQB1*0603 risk, HSV-1/VZV reactivation, Chagas T. cruzi (exclude), Allgrove syndrome, Down syndrome, familial form (<5%)
2. **Autoimmune ganglionitis** — anti-myenteric IgG, CD8⁺ T cytotoxicity, Th17/IL-23, Treg loss, mast cells, lymphocytic fibrosis, ICC loss
3. **Neurochemistry** — nNOS → NO → sGC → cGMP; VIP/PACAP → VPAC1 → cAMP; counter-balance of ACh/SP excitatory; GABA inhibitory
4. **LES smooth muscle** — Cav1.2 → Ca²⁺ → MLCK; MLCP regulation by cGMP/cAMP; RhoA/ROCK Ca²⁺-sensitization; K-ATP hyperpolarization
5. **Esophageal body** — swallow → propulsive peristalsis → deglutitive inhibition; aperistalsis types I/II/III (DCI, pan-esophageal pressurization, spasm)
6. **Chicago Classification v4.0** — HRM IRP > 15 mmHg, EndoFLIP distensibility, TBE column at 1/2/5 min, EGD birdbeak, provocative maneuvers
7. **Drug PK** — ISDN SL, nifedipine SL, sildenafil PO, tadalafil PO, intra-LES botulinum toxin A; CYP3A4 dependence
8. **Drug PD** — NO donation (ISDN), Cav1.2 blockade (nifedipine), PDE5 inhibition (sildenafil/tadalafil), SNAP-25 cleavage (botox); Bliss-independent combination
9. **Procedures** — pneumatic dilation (graded 30→35→40 mm), Heller myotomy + Dor/Toupet, POEM (long for Type III)
10. **Clinical endpoints** — dysphagia, regurgitation, chest pain, weight loss → **Eckardt 0–12**, TBE 5-min column, residual IRP, GERD-HRQL
11. **Long-term complications** — sigmoid megaesophagus, esophageal SCC (16-fold), aspiration pneumonia, malnutrition, esophageal candidiasis
12. **Patient covariates** — age, sex, BMI, CYP3A4 phenotype, cardiac history, disease duration, Chicago subtype, surgical candidacy
13. **Pivotal trials & guidelines** — Boeckxstaens 2011 NEJM, Werner 2019 NEJM, Ponds 2019 JAMA, Pasricha 1995, Triadafilopoulos 1991, Bortolotti 2000, ACG 2020, ISDE 2018
14. **Safety / AE** — nitrate headache/hypotension/tolerance, CCB edema, PDE5 NAION, botox heartburn, PD perforation 1–3%, POEM reflux 30–50%
15. **mrgsolve v2 state variables** — INFL, INH, TONE, SNAP, DIL, MYO, SPCUT, FUNDO, IRP, EGJ conductance, RET, diameter, AET, SYM, BW, Eckardt; dashed edges link each to the biology it represents

---

## mrgsolve Model (v2)

### ODE compartments (24, time unit = hours)
**PK (10):** IDEP/ICEN (isosorbide dinitrate SL), NDEP/NCEN (nifedipine), SDEP/SCEN (sildenafil),
TDEP/TCEN (tadalafil), BONT (free intra-LES toxin), SNAP (fraction of cholinergic terminals blocked)

**Disease (14):** INFL (ganglionitis), INH (inhibitory neurons), TONE (LES tone), DIL (dilation
disruption, heals), MYO (myotomy disruption), SPCUT (myotomy over spastic body), FUNDO (Dor),
RET (retained volume), DREV/DIRR (reversible / fixed dilatation), SYM (symptom items),
BW (weight), AET (acid exposure), VASO (vasodilator AE index)

Core chain: INH ↓ → tone ↑ and deglutitive relaxation ↓ → IRP ↑ → EGJ conductance
`1/(1+(IRP/15)^5)` ↓ → retention ↑ → Eckardt items. Drugs lower tone (cGMP axis shared by
nitrate and PDE5 inhibitors; Ca²⁺; cholinergic share for BoNT); procedures add disruption
`1 − exp(−EFF·(DIL+MYO))`; POEM cuts further across the spastic body than LHM; Dor halves reflux drive.

### Scenarios (11)
No treatment · ISDN 5 mg SL before meals · nifedipine 20 mg SL · sildenafil 50 mg · tadalafil 20 mg
daily (exploratory) · BoNT 100 U · BoNT 100 U ×2 · pneumatic dilation 30 + 35 mm · LHM + Dor · POEM ·
BoNT then POEM at 6 months.

### Calibration (virtual population n = 400, success = Eckardt ≤ 3)
| Endpoint | Model | Observed |
|---|---|---|
| PD + re-dilation, 2 y / 5 y | 86.8 % / 78.2 % | 86 % (EAT) / 82 % (Moonen) |
| LHM + Dor, 2 y / 5 y | 93.5 % / 83.0 % | 90 % (EAT), 81.7 % (Werner) / 84 % |
| POEM, 2 y | 93.0 % | 92 % (Ponds), 83 % (Werner) |
| PD single series, 2 y | 73.2 % | 54 % (Ponds) — not reproduced |
| BoNT 100 U, 1 y | 26.8 % | 32 % (Vaezi) |
| Abnormal acid exposure, 2 y: PD / LHM / POEM | 11 / 18 / 41 % | 15 / 23 % (EAT); 17 / 39 % (Repici) |
| ISDN 5 mg / nifedipine 20 mg / sildenafil 50 mg max LESP fall | 61 / 43 / 47 % | 63.5 / 46.7 / ~50 % |

---

## Shiny App — 8 Tabs

Patient profile · PK · PD (LES / manometry) · Clinical endpoints · Scenario comparison ·
Biomarkers (TBE, diameter, retention, AET) · Trial validation (virtual-population replays) · About

---

## Usage

```bash
dot -Tsvg ach_qsp_model.dot -o ach_qsp_model.svg
dot -Tpng -Gdpi=150 ach_qsp_model.dot -o ach_qsp_model.png
Rscript ach_mrgsolve_model.R          # runs all verification checks
```

```r
ACH_SOURCE_ONLY <- TRUE; source("ach_mrgsolve_model.R")
o <- ach_simulate(ach_scenarios[["POEM"]], days = 730, subtype = 3)
plot(o$day, o$ECK, type = "l")
shiny::runApp("ach_shiny_app.R")
```

---

## Disease-specific quick-reference (Korean / English)

| 한국어 | English |
|---|---|
| 식도이완불능증 | Achalasia |
| 하부식도괄약근 | Lower esophageal sphincter (LES) |
| 통합 이완 압력 | Integrated relaxation pressure (IRP) |
| 시간 바륨 식도조영 | Timed barium esophagram (TBE) |
| 풍선확장술 | Pneumatic dilation (PD) |
| 헬러근절개술 | Heller myotomy (LHM) |
| 경구 내시경 근절개술 | Per-oral endoscopic myotomy (POEM) |
| 미엔테릭 신경총 | Myenteric (Auerbach's) plexus |
| 카할 간질세포 | Interstitial cells of Cajal (ICC) |
| 거대식도증 | Megaesophagus |

---

*Built by Claude Code Routine on 2026-06-30; validated and rewritten (v2) on 2026-12-09.
See repository root for full gallery.*
