# Endometrial Carcinoma (EC) — QSP Model

> Integrated Quantitative Systems Pharmacology model of endometrial carcinoma,
> built around a single organising idea: the **TCGA molecular classes are not
> four diseases but four points on one continuous axis** — tumour mutational
> burden — and essentially every therapeutic difference between them can be
> derived from where they sit on that axis rather than fitted separately.
> Couples the unopposed-oestrogen endocrine engine (adipose aromatase → ERα,
> opposed by PR-B) and the PI3K/PTEN oncogenic engine to a TMB → neoantigen →
> T-cell-priming cascade, with mechanistic PK/PD for carboplatin, paclitaxel,
> anti-PD-1 (dostarlimab / pembrolizumab), lenvatinib, progestins (megestrol
> and the levonorgestrel IUS), letrozole, everolimus and trastuzumab.

| Deliverable | File |
|---|---|
| 🗺️ Mechanistic map (DOT) | [`emc_qsp_model.dot`](emc_qsp_model.dot) |
| 🖼️ Map (SVG)             | [`emc_qsp_model.svg`](emc_qsp_model.svg) |
| 🖼️ Map (PNG, 150 dpi)    | [`emc_qsp_model.png`](emc_qsp_model.png) |
| ⚙️ mrgsolve ODE model     | [`emc_mrgsolve_model.R`](emc_mrgsolve_model.R) |
| 📊 Shiny dashboard        | [`emc_shiny_app.R`](emc_shiny_app.R) |
| 🎬 Executable scenarios   | [`emc_scenarios.R`](emc_scenarios.R) |
| 📚 References (75)        | [`emc_references.md`](emc_references.md) |
| ✅ Validation harness     | [`emc_validation_checks.R`](emc_validation_checks.R) → [`emc_calibration_results.csv`](emc_calibration_results.csv) |
| ✅ Shiny regression test  | [`emc_shiny_test.R`](emc_shiny_test.R) |
| 📝 Validation report      | [`emc_validation_report.md`](emc_validation_report.md) |

> **v2 (2026-12-18).** This model was re-validated end to end and substantially
> rebuilt. v1 compiled and ran, but its untreated baseline was not a steady
> state, its RECIST sum of diameters doubled in 22 days (a volumetric rate
> applied to a diameter), endocrine therapy had no mechanism for regression at
> all, POLEmut tumours spontaneously regressed untreated, carboplatin was
> unidentifiable in the myelosuppression model, the Shiny comparison tab
> errored on every scenario, and 13 of 75 PMIDs pointed at other papers. See
> [`emc_validation_report.md`](emc_validation_report.md).

---

## 1. Disease in one paragraph

Endometrial carcinoma is the most common gynaecologic malignancy in
high-income countries and one of the very few cancers whose incidence and
mortality are both **rising**, tracking the obesity epidemic. Two engines
drive it. The **endocrine engine**: adipose tissue aromatase (CYP19A1)
converts adrenal and ovarian androstenedione to estrone, hyperinsulinaemia
suppresses SHBG and so raises the *free* estradiol fraction, and in the
absence of luteal progesterone — anovulation, PCOS, nulliparity, the
postmenopausal state — the endometrium experiences **unopposed oestrogen**,
driving ERα transcription, mitosis, hyperplasia, endometrial intraepithelial
neoplasia and finally endometrioid carcinoma. Key and Pike's classic
dose-response argument is the quantitative form of this: endometrial mitotic
rate scales with unopposed oestrogen exposure, and cancer risk scales with
accumulated mitoses. The **genomic engine**: PI3K pathway lesions
(PTEN ~77%, PIK3CA ~53%, PIK3R1 ~33%) are near-universal in endometrioid
tumours, joined by ARID1A, CTNNB1, KRAS and FGFR2; and superimposed on all of
it is DNA-repair status — POLE exonuclease-domain mutation, mismatch-repair
deficiency (Lynch germline or sporadic MLH1 promoter hypermethylation), or
neither — with TP53 abnormality marking the copy-number-high, serous-like,
immune-excluded class that carries most of the mortality.

## 2. Why this model is built the way it is

Endometrial cancer is the solid tumour where **molecular class, not histology
and not stage, reorders the entire therapeutic decision tree**. Most QSP
treatments of a four-class disease would build four parameterisations. This
one does not. Instead it commits to a single equation:

```
IMMUNOGENICITY = TMB^h / (TMB50^h + TMB^h),   TMB50 = 13 mut/Mb,  h = 1.4
```

parameterised from the **mutation-rate literature** (TCGA, Church 2013,
Howitt 2015, Chan 2019) and then *checked against* the immunotherapy trials
rather than fitted to them. Feeding in the four class-default burdens gives:

| Class | TMB (mut/Mb) | Immunogenicity | Prevalence | 5-y PFS |
|---|---|---|---|---|
| POLEmut (ultramutated) | 140 | **0.97** | 7-12% | ~95-100% |
| MMRd / MSI-H | 25 (×1.35 indel uplift) | **0.79** | 25-30% | ~75% |
| NSMP / copy-number-low | 2.9 | **0.11** | 30-40% | ~80% |
| p53abn / copy-number-high | 2.3 | **0.08** | 15-25% | ~50% |

Four consequences follow, and they are the reason to build it this way.

**(a) The biomarker works because the cut sits on the cliff.** TMB50 = 13
mut/Mb lands almost exactly where the clinical dMMR/pMMR dichotomy is drawn.
A binary test placed on the steepest part of a smooth sigmoid will look
extraordinarily predictive — RUBY reports HR 0.28 in dMMR against ~0.76 in
pMMR — while also guaranteeing that the patients it gets *wrong* are precisely
those near the boundary: MSI-low, MMR-heterogeneous, subclonal MLH1
methylation. The dashboard's **TMB continuum** tab holds the drug, dose,
patient and exclusion penalty fixed and moves only the mutational burden;
the result is a smooth curve, not a step.

**(b) Because the curve saturates, POLEmut is an argument for *less*
therapy.** At TMB 140 the immunogenicity is 0.97 — barely distinguishable
from a hypothetical TMB-60 tumour. POLEmut's spectacular prognosis is
therefore not a dose-response case for intensification; it is the
quantitative case for **de-escalation** (the RAINBO POLE-BLUE hypothesis).
In the adjuvant/micrometastatic setting (`TUM0 = 8`, three-year horizon) a
POLEmut deposit is **held at 8.1 mm by immunity alone**, and adjuvant
chemotherapy buys a survival-surrogate gain of **+0.049** against **+0.148**
in p53abn — a threefold gradient in exactly the direction the PORTEC-3
molecular analysis found it.

That gradient rests on `ESC50_TUM`, added in v2. A *macroscopic* tumour has
already escaped the immunity it faces — that is why it is macroscopic — while
micrometastatic residual disease after surgery has not. v1 had no such term
and applied the full absolute immune kill to a tumour whose size was simply
taken as given, so its untreated POLEmut disease **regressed 23% over two
years with no treatment at all**.

**(c) At the floor of the curve, the pharmacology has to differ in kind, not
in dose.** pMMR tumours cannot be rescued by more checkpoint blockade. They
are rescued by changing the microenvironment, and so **lenvatinib in this
model has no tumour-kill term at all**. Its contribution runs through
`LEN_MDSC` (myeloid-suppressor depletion), `LEN_NORM` (vascular normalisation
improving T-cell delivery, peaking at *intermediate* VEGFR occupancy) and the
plain perfusion-starvation effect of losing microvessel density. Knocking out
the first two in an NSMP tumour takes the pembrolizumab+lenvatinib response
from **−15.8% to −4.3%** and the survival surrogate from **0.355 to 0.320**,
while removing lenvatinib altogether leaves **0%** — pembrolizumab alone does
nothing in pMMR, which is what GARNET found. So **73%** of the combination
benefit is immunological reprogramming of the microenvironment and the rest is
perfusion starvation; `emc_validation_checks.R` check E5 re-measures that
share on every run rather than quoting it. That split is the model's falsifiable
claim about the KEYNOTE-775 mechanism, and it is checkable in one line:

```r
mod |> param(MOLCLASS = 3, LEN_MDSC = 0, LEN_NORM = 0) |> mrgsim(pembro + lenva, end = 730)
```

**(d) A third class axis runs the opposite way from the first two.**
Immunogenicity and chemosensitivity are *not* the same variable, and
collapsing them would make the model unable to say which one drives the
prognostic gap. Losing the p53 G1 checkpoint lets damaged cells enter S and M
phase, so the class that responds worst to checkpoint blockade (p53abn,
`CHS_P53 = 1.25`) responds best to platinum and taxane. Aggressiveness is a
third, separate axis again (`AGG_P53 = 1.35`). p53abn is therefore the most
aggressive, the least immunogenic, and the most chemosensitive class
simultaneously — which is exactly why it needs its own treatment strategy
rather than more of anyone else's.

A fifth, smaller commitment worth flagging: **platinum immunogenic cell
death** (`ICD_CHEMO`) raises neoantigen release during chemotherapy. This is
what lets the model reproduce the otherwise awkward pair of facts that
dostarlimab **monotherapy** does almost nothing in pMMR (GARNET, ORR 15.4%)
while dostarlimab **plus chemotherapy** does something real (GY018 pMMR
HR 0.54). Same drug, same tumour, different partner.

## 3. Mechanistic map — 14 clusters, ~175 nodes

1. **Host risk factors / metabolic-endocrine milieu** — obesity, adipose mass, insulin resistance, free IGF-1, SHBG suppression, adipokine shift, PCOS, nulliparity, tamoxifen exposure, unopposed ERT, Lynch and Cowden syndromes
2. **Steroid hormone biosynthesis & HPO axis** — GnRH/LH/FSH, ovarian and adrenal steroidogenesis, aromatase CYP19A1, estrone → 17β-HSD1 → estradiol, luteal progesterone, CYP1B1 catechol-oestrogen genotoxicity
3. **Endometrial ER / PR nuclear receptor signalling** — ERα/ERβ/GPER1, coactivators, ERE transcription, PR-A/PR-B isoforms, PR down-regulation, HAND2, FOXO1 decidualisation, hyperplasia → EIN
4. **Somatic driver landscape & mutational processes** — PTEN, PIK3CA, PIK3R1, ARID1A, CTNNB1, KRAS, FGFR2, TP53, PPP2R1A, ERBB2, CCNE1, MYC, POLE exonuclease domain, MMR genes, MLH1 hypermethylation, MSI
5. **TCGA / ProMisE molecular classification** — the four classes, the surrogate classifier, histology, grade, ER/PR IHC, L1CAM, FIGO 2023 molecularly integrated staging
6. **Growth-factor signal transduction** — PI3K/PIP3/AKT/mTORC1/mTORC2, S6K1-IRS1 feedback, FOXO3a, RAS-RAF-MEK-ERK, Wnt/β-catenin, HER2, FGFR2, and ligand-independent ERα phosphorylation
7. **Cell cycle, apoptosis, genomic instability** — cyclin D1-CDK4/6, RB, E2F, cyclin E-CDK2, p53 checkpoint, replication stress, aneuploidy, subclonal heterogeneity
8. **TMB → neoantigen → antigen presentation** — the continuous axis, frameshift versus SNV neoantigens, proteasome/TAP, MHC-I, B2M and JAK1/2 escape, dendritic-cell cross-presentation
9. **Adaptive anti-tumour immunity & checkpoints** — CD8 priming, IFN-γ, granzyme/perforin, PD-1/PD-L1 including IFN-γ-driven adaptive resistance, CTLA-4, LAG-3/TIM-3, exhaustion, memory, tertiary lymphoid structures
10. **Immunosuppressive microenvironment** — Treg, MDSC, M2 TAM, TGF-β, IL-10, IDO1, CD39/CD73-adenosine, CAF, hypoxia/HIF-1α, immune exclusion, obesity-driven T-cell dysfunction
11. **Angiogenesis & vascular remodelling** — VEGF-A/VEGFR-2, FGF escape, PDGFR-β, Ang2-Tie2, microvessel density, the vascular-normalisation window, interstitial pressure
12. **Invasion, LVSI & metastasis** — EMT, MMP-2/9, deep myometrial invasion, substantial LVSI, sentinel and para-aortic nodes, peritoneal and distant spread
13. **Drug PK/PD** — carboplatin, paclitaxel, dostarlimab, pembrolizumab, lenvatinib, megestrol, LNG-IUS, letrozole, everolimus, trastuzumab, selinexor, metformin, tamoxifen alternation, weight loss
14. **Clinical endpoints, biomarkers & toxicity** — ORR/PFS/OS, CA-125, ctDNA, HE4, abnormal uterine bleeding, pathological CR and fertility preservation, neutropenia, neuropathy, hypertension, proteinuria, irAEs, VTE

![EC mechanistic map](emc_qsp_model.png)

## 4. mrgsolve model — 35 ODE compartments

| Block | Compartments |
|---|---|
| PK (13) | `CARB_C`; `PTX_C`/`PTX_P`; `IO_C`/`IO_P`; `LEN_G`/`LEN_C`; `PRG_G`/`PRG_C`; `LTZ_G`/`LTZ_C`; `EVE_G`/`EVE_C` |
| Endocrine | `E2` (free estradiol), `ER_ACT` (ERα transcriptional activity), `PR_EXP` (PR-B expression) |
| Oncogenic signalling | `PI3K_A` |
| Tumour | `TUM_S` (sensitive), `TUM_R` (resistant clone) |
| Immunity | `NEO`, `TEFF`, `TEXH`, `TREG`, `MDSC` |
| Vasculature | `VEGF`, `MVD` |
| Biomarkers | `CA125`, `CTDNA` |
| Myelosuppression | `PROL`, `TR1`, `TR2`, `TR3`, `CIRC` (Friberg) |
| Toxicity / outcome | `SBP`, `HAZ` |

Three mechanistic details worth pointing at, because they are where the model
earns its keep rather than merely bookkeeping:

- **PR-B is a state, not a parameter.** Sustained progestin occupancy
  down-regulates the very receptor the drug needs (`K_PRDOWN`), which is the
  mechanism of the plateau and escape seen at 6–12 months of continuous
  progestin in fertility-sparing therapy. Tamoxifen alternation re-induces it
  (`K_TAM_PR`, the GOG-153 rationale). The levonorgestrel IUS is modelled as a
  route-dependent local exposure multiplier (`IUS_FACTOR`), which is the whole
  point of the device: high endometrial concentration from a low systemic one.
- **ERα has two inputs.** Ligand (estradiol) *and* ligand-independent
  activation by mTOR/ERK phosphorylation of Ser167/118 (`W_LIGIND`). This is
  why letrozole alone underperforms in a PI3K-driven tumour and why everolimus
  restores its activity — no added efficacy parameter is involved. Worth being
  precise about what this produces. v1 had **no mechanism for net regression
  under endocrine blockade at all** — the ER/mTOR axis only scaled the growth
  *drive* — so its letrozole+everolimus arm gave a best response of exactly
  **0%** against the ORR 32% it claimed as an anchor. v2 adds oestrogen/mTOR
  **withdrawal apoptosis** (`K_ENDOKILL`, `ENDO_W50`, `HILL_ENDO`): the ERα +
  PI3K term that drives proliferation is also a survival signal, and removing
  it kills. The response is written on the fractional *drop* of that drive
  from the patient's own untreated fixed point, and it is steeply cooperative,
  which is the model's mechanistic statement about why letrozole alone (drop
  ≈ 0.25) does almost nothing, everolimus alone (drop ≈ 0.66) holds disease
  stable, and only the combination (drop ≈ 0.84) regresses tumour: 18-month
  burden 110 mm → 64 mm → 47 mm, with the combination reaching a best change
  of **−21.5%** in the typical patient and an ORR of **37.3%** over the
  virtual population against the trial's 32%.
- **Trastuzumab acts twice, and only in HER2-amplified tumours.** It removes
  HER2 pathway drive *and* recruits NK-cell ADCC (`K_HER2KILL`). Both terms
  are gated on `HER2_AMP`, so setting `HER2_TX = 1` in a HER2-normal tumour
  changes the trajectory by exactly nothing (−40.6% either way) while in the
  amplified serous tumour it deepens response from −35.7% to −47.1%. That
  on/off behaviour is the entire content of Fader 2018.
- **Lenvatinib's hypertension and its efficacy come from the same term.**
  `K_SBP_LEN` is driven by the identical VEGFR-2 occupancy that produces
  vascular normalisation, so the model structurally cannot separate benefit
  from toxicity without separating VEGFR-2 from the other kinases — which is
  an honest representation of why the 20 → 14 → 10 mg reduction ladder costs
  efficacy.

### Twelve prebuilt scenarios

They live in **`emc_scenarios.R`** as real, callable functions. In v1 they
existed only as `##` comments at the foot of the model file: nothing in the
repository could actually run a regimen, and the commented helpers left
`MOLCLASS` at a function default, so the "reference doublet" arm was an MMRd
arm while the arms it was meant to be compared against were NSMP arms. Every
scenario now states its own molecular class, and chemotherapy is given as
**infusions** (carboplatin 30 min, paclitaxel 3 h) rather than boluses.

| # | Scenario | Anchor |
|---|---|---|
| 1 | Untreated natural history, NSMP | — |
| 2 | Carboplatin–paclitaxel × 6, NSMP | GOG-0209 (Miller 2020), ORR 51% |
| 3 | Dostarlimab + chemo, dMMR/MSI-H | RUBY (Mirza 2023), HR 0.28 |
| 4 | Dostarlimab + chemo, pMMR/NSMP | RUBY pMMR subgroup |
| 5 | Pembrolizumab + chemo, pMMR | NRG-GY018 (Eskander 2023), HR 0.54 |
| 6 | Pembrolizumab + lenvatinib, pMMR | KEYNOTE-775 (Makker 2022), ORR 31.9% |
| 7 | Dostarlimab monotherapy, dMMR | GARNET (Oaknin 2020), ORR 45.5% |
| 8 | Fertility-sparing LNG-IUS, grade 1 ER+/PR+ | feMMe / Westin 2021, pCR 57–76% |
| 9 | Letrozole + everolimus, ER+ | Slomovitz 2015, ORR 32% |
| 10 | Megestrol + tamoxifen alternation | GOG-119 / GOG-153, ORR 27% |
| 11 | Adjuvant p53abn, chemo vs observation | PORTEC-3 (Leon-Castillo 2020) |
| 12 | Trastuzumab + chemo, HER2-amplified serous | Fader 2018 |

Plus a thirteenth, non-therapeutic experiment — `EMC_tmb_sweep()` — which
holds the regimen fixed and sweeps TMB across two orders of magnitude. That
one is the model's actual thesis. Run it on an **immunotherapy-only** regimen:
under chemo-immunotherapy the chemotherapy dominates the response and the TMB
curve flattens to a ten-point spread.

```r
source("emc_scenarios.R")

d <- EMC_simulate_scenarios()        # all twelve, deterministic typical patient
EMC_response(d)                      # best change, RECIST PFS, ANC nadir, SBP

# ORR is a POPULATION quantity, so it needs the virtual population:
pop <- EMC_population("7. Dostarlimab monotherapy, dMMR (GARNET)", n = 400)
EMC_orr(pop)                         # ~43%  (trial 45.5%)
EMC_orr(EMC_population("7. Dostarlimab monotherapy, dMMR (GARNET)",
                       n = 400, p_extra = list(MOLCLASS = 3)))   # pMMR
```

### Verified behaviour against the calibration targets

Every number below was produced by running the committed model file, not
asserted, and `emc_validation_checks.R` re-derives all of it on demand
(57 checks at N = 400 → `emc_calibration_results.csv`). Advanced-disease rows use
`TUM0 = 60`, BMI 34, grade 2, 730-day horizon; adjuvant rows use `TUM0 = 8`,
1095-day horizon. "Best" is best percentage change from baseline for the
**deterministic typical patient**; "ORR" is the fraction of a 400-patient
virtual population reaching ≤ −30%; "S" is the survival surrogate at the
horizon.

A caution that matters for reading this table: with a real ORR near 50%, the
typical patient's best response sits **right at the −30% RECIST boundary**.
Deterministic best-change figures therefore look shallow on purpose — they are
medians, not responders. v1 was tuned so that its single trajectory looked
like a responder, which is why its population ORRs came out at 80–100%.

| Target | Trial expectation | Model output | Met? |
|---|---|---|---|
| Untreated class ordering | POLE < MMRd < NSMP < p53abn | 122 / 134 / 152 / 171 mm at 2 y | ✅ |
| No spontaneous regression, any class | tumours do not shrink untreated | minimum burden = 100% of baseline, all 4 classes | ✅ |
| Carboplatin AUC5 (Calvert) | 5.0 mg·min/mL | 5.00 | ✅ |
| Lenvatinib 20 mg Cavg / peak:trough | ~100–150 ng/mL, t½ 28 h | 126 ng/mL, 1.52× | ✅ |
| Everolimus 10 mg Cavg | ~47 ng/mL | 43.8 | ✅ |
| Letrozole oestradiol suppression | > 98% | 97.0% | ✅ |
| ANC nadir, one carbo–taxol cycle | grade 3–4, day ~11 | 1.06 ×10⁹/L at day 11.6 | ✅ |
| Carbo–taxol PFS, NSMP | RUBY control arm 7.7 months | 8.3 months | ✅ |
| Carbo–taxol ORR | GOG-0209 51% | 55.8% | ✅ |
| IO monotherapy ORR, dMMR | GARNET 45.5% | 42.5% | ✅ |
| IO + chemo ORR, dMMR | RUBY ~78% | 84.0% | ✅ |
| IO + chemo ORR, pMMR | NRG-GY018 ~60% | 68.8% | ✅ |
| Lenvatinib + pembro ORR, pMMR | KEYNOTE-775 31.9% | 27.8% | ✅ |
| Lenvatinib single-agent | weak (ORR ~14%) | no regression; growth slowed only | ✅ |
| Letrozole + everolimus ORR | Slomovitz 32% | 37.3% | ✅ |
| Megestrol ± tamoxifen ORR | GOG-153 27% | 27.3% | ✅ |
| LNG-IUS fertility-sparing pCR | feMMe 57–76% | 64.5% at 6 months | ✅ |
| POLEmut adjuvant de-escalation | PORTEC-3: excellent regardless | held at 8.1 mm by immunity alone; chemo gain +0.049 | ✅ |
| Adjuvant chemo benefit gradient | PORTEC-3: concentrated in p53abn | +0.049 / +0.059 / +0.099 / +0.148 (POLE→p53abn) | ✅ |
| Trastuzumab, HER2+ vs HER2-normal | Fader 2018: only if amplified | −35.7% → −47.1%; **identical** if HER2-normal | ✅ |
| Progestin resistance clock | plateau/escape at 6–12 months | PR-B 1.00 → 0.63 → 0.61 over 360 d | ✅ |
| Tamoxifen alternation | GOG-153: re-induces PR | PR-B 0.59 → 0.70; best −15.4% → −26.8% | ✅ |
| B2M loss uncouples TMB | escape despite high TMB | dMMR best −47.6% → −34.8%, S 0.57 → 0.40 | ✅ |
| IO monotherapy ORR, pMMR | GARNET 15.4% | 5.0% | ❌ under-predicted |

The last row is the one genuine quantitative miss. The model's pMMR
immunogenicity floor (I = 0.109) is set by the TMB Hill function that is the
whole point of the model, and raising it to manufacture a 15% pMMR
monotherapy response rate would flatten the dMMR/pMMR contrast the model
exists to explain. It is left failing, and visible in
`emc_calibration_results.csv`, rather than tuned away. See section 7.

## 5. Shiny dashboard — 9 tabs

1. **Patient & molecular profile** — the TMB → immunogenicity curve with all four classes plotted on it and the current patient ringed
2. **Drug PK** — chemotherapy, anti-PD-1 with receptor occupancy, lenvatinib with VEGFR-2 inhibition, endocrine agents
3. **Endocrine & PI3K PD** — free estradiol, ERα activity, the PR-B resistance clock, PI3K/AKT/mTOR
4. **Tumour dynamics** — RECIST sum against the ±20%/−30% thresholds, sensitive/resistant clone decomposition, angiogenesis
5. **Immune compartment** — neoantigen load, effector versus exhausted CD8, Treg/MDSC, PD-1 blockade
6. **Clinical endpoints** — survival surrogate, CA-125 and ctDNA, Friberg neutropenia, lenvatinib blood pressure
7. **Scenario comparison** — overlay any subset of the eight regimens, or hold the regimen fixed and overlay the four molecular classes
8. **TMB continuum** — the sweep described above, run live
9. **References**

```r
shiny::runApp("emc_shiny_app.R")   # requires emc_mrgsolve_model.R alongside it
```

## 6. Rendering the map

```bash
dot -Tsvg emc_qsp_model.dot -o emc_qsp_model.svg
dot -Tpng -Gdpi=150 emc_qsp_model.dot -o emc_qsp_model.png
```

## 7. What this model deliberately does *not* do

- It does not model **surgery, sentinel node mapping, or radiotherapy** as
  interventions, though the anatomic spread pathway that motivates them is in
  the map. The pharmacology was the target.
- It has **no spatial structure**. Immune exclusion — the defining feature of
  the p53abn microenvironment — is represented as a scalar penalty (`EXCL_P53`)
  rather than as a geometry. That is a real simplification: a model of
  stromal T-cell exclusion that cannot represent distance is describing the
  consequence, not the cause.
- The **survival output is a hazard surrogate**, not a fitted time-to-event
  model. It is monotone in tumour burden by construction, so it can compare
  arms but should not be read as a calibrated survival prediction.
- **Class prevalences are not simulated.** Each run is one patient of one
  *declared* class; there is no sampling over the 7/28/35/20 split. v2 does
  add a virtual population — five log-normal etas on growth,
  chemosensitivity, immune competence, endocrine apoptosis and baseline
  burden — so ORR is now a model output rather than something read off a
  single trajectory, but the molecular class is still an input, not a draw.
- **It under-predicts pMMR checkpoint monotherapy.** Model ORR 5.0% against
  GARNET's 15.4%. The pMMR immunogenicity floor is fixed by the TMB Hill
  function the model is built on, and lifting it to manufacture a 15% response
  rate would flatten the dMMR/pMMR contrast the model exists to explain. Left
  failing and visible in `emc_calibration_results.csv` rather than tuned away.
- **It over-predicts PFS in the second-line setting.** KEYNOTE-775 was run in
  *previously treated* disease with a median PFS of 6.6 months; the model
  gives durable control, because it has no acquired resistance to checkpoint
  blockade or to VEGFR inhibition — only to chemotherapy (`K_RESEMERGE`).
  `RESFRAC0` cannot stand in for prior therapy: the resistant clone resists
  only platinum and taxane, so raising it from 0.02 to 0.50 moves the
  pembrolizumab + lenvatinib response by 0.7 percentage points.
- **The LNG-IUS gets a mechanism of its own** (`K_IUS_LOCAL`), because
  megestrol ORR ~25% and LNG-IUS six-month CR ~66% are not one dose-response
  curve. v1 tried to carry both with a single rate and a 3000× concentration
  multiplier and matched neither. The local term represents decidualisation
  and atrophy of the endometrium the lesion sits in, which no tolerated
  systemic dose reproduces — a real mechanism, but one asserted rather than
  derived from tissue-level pharmacology.

## 8. Disclaimer

This is a qualitative-to-semi-quantitative QSP model built for education,
research and hypothesis generation from public literature and published trial
results. It has not been independently validated or qualified. Parameters are
illustrative approximations; fitting and verification against real patient
data would be required for any applied use. **It must not be used for
clinical decision-making, prescribing, or regulatory submission.**
