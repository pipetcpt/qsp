# Dementia with Lewy Bodies QSP model — validation report

**Date (UTC):** 2026-12-17 · **Validated by:** Claude Code · `claude-opus-5-5`
(Claude Opus 5.5) · **Verdict:** PARTIAL → PASS (v1.1, repaired in place, no
rebuild) · **Queue position:** 123/416

| Area | Result |
|------|--------|
| References | 158/158 PMIDs verified against PubMed (v1: 0 PMIDs, every link was a search query; 5 titles did not exist) |
| ODEs | 66 states, units consistent; all 15 fast states now start on their quasi-steady state (v1: 6) |
| Code | compiles and runs end to end (v1 did too); solver-independent; 3 silent code defects fixed |
| Calibration | **62/66 checks pass** (31 FIT, 35 HELD OUT); 4 recorded misses — the AD comparator's survival (C7, C8) and the two levodopa checks of §2.10 (E13, F10) |
| Shiny | 82/82 forced `testServer` renders over 4 input configurations; 11 tabs in headless Chromium, 0 output errors; 2 bugs fixed |
| Map | 4 sign errors fixed (chained edges), v1.1 nbM path added, re-rendered (21 clusters, ~193 nodes) |

Environment: R 4.3.3, mrgsolve 2.0.1, Graphviz 2.42.2, LSODA rtol = atol = 1e-8.

> **Two sessions validated this model on the same day and their work has been
> merged.** They agreed independently on the two Shiny defects (§2.6, §2.7) and
> on the reference problem (§2.8) — the second session found the same
> duplicate-`PHENO` bug and the same leaked random effects without having seen
> this report. The merge kept this session's recalibrated model, which is
> fitted to Kramberger 2017 and the Mori 2024 meta-analysis, and ported in the
> second session's distinctive finding, **§2.10**, which falsifies half of the
> model's first structural commitment. §5 carries that session's diagnosis of
> the motor-progression limitation. Checks E13 / F9 / F10 come from it.

---

## 1. What v1 got right

This is the first model in the queue whose author clearly ran it: it compiled
first time, and all 23 scenarios plus the `chei_ratio()`, `neuroleptic_demo()`,
`levodopa_demo()` and `ambroxol_demo()` read-outs reproduced the header numbers
to the last digit. Its structural ideas (one presynaptic × postsynaptic ×
occupancy transducer for three transmitter systems; fluctuation as depth in a
bistable region; hallucinations as a product of three deficits; a GBA1 loop the
author tested for bistability and then honestly demoted to monostable) are sound
and were kept. The problems were in what it was calibrated *to*, and in code
paths the header did not exercise.

## 2. What was wrong

### 2.1 The natural history ran at twice the published rate

The header listed "MMSE decline −4 to −5 /yr" as the literature value. The
model's own reference #147 (Kramberger 2017, J Alzheimers Dis, 835 DLB patients
from 18 centres) reports **2.1 points per year** in DLB, 1.8 in PDD and 1.6 in
AD; Burn 2006 gives −3.9 over two years. v1 produced:

| | y0 | y1 | y2 | y3 | y5 | 3-year rate |
|---|---|---|---|---|---|---|
| v1 DLB MMSE | 23.9 | 20.8 | 18.2 | **11.2** | 4.7 | **4.2 /yr** |
| v1.1 DLB MMSE | 24.9 | 23.0 | 21.7 | 18.8 | 14.4 | 2.03 /yr |

The 6.9-point drop in year 3 came from the attention state falling off the upper
branch of its cubic (ATTM 0.60 → −0.89 within weeks), weighted at 2.6 MMSE
points per unit of attention deficit. Synaptic loss supplied most of the rest.
The fix was `KLSYN` 0.00067 → 0.00035 and `WATTC` 2.6 → 0.8. A 2.9-point step
remains in year 3 (recorded as a limitation).

### 2.2 Cholinesterase inhibitors were over-predicted

| 12-week ΔMMSE vs untreated | v1 | v1.1 | Evidence |
|---|---|---|---|
| Donepezil 10 mg | +2.26 | **+1.64** | Mori 2024 meta-analysis of 3 RCTs: +1.50 (0.67–2.34) |
| Rivastigmine 6 mg BID | **+3.68** | +2.20 | no ChEI trial shows more than the donepezil CI |
| Rivastigmine 9.5 mg/24 h | +3.42 | +2.26 | IDEAL: patch ≈ capsule efficacy |

v1's own limitations section conceded the rivastigmine number was implausible.
`WACHC` 6 → 4 and `KCARB` 0.765 → 0.40 bring both drugs inside the meta-analysis
interval while keeping the rivastigmine NPI effect near McKeith 2000
(−26% vs ~30%).

### 2.3 PK disagreed with the labels in four places

| Drug | Quantity | v1 | v1.1 | Source |
|---|---|---|---|---|
| Rivastigmine patch 9.5 mg/24 h | AUC / 6 mg BID capsule AUC | **0.60** | 1.00 | Mercier 2007: not different |
| | Cmax | 4.2 ng/mL | 7.0 | Kurz 2009: 8.7 |
| Donepezil | terminal t½ | **129 h** | 77 h | label ~70 h |
| Levodopa (+ carbidopa) | t½ | **0.97 h** | 1.5 h | label 1.5 h — v1's own comment said 1.5 h but the brain-transfer constant added a second elimination route |
| Pimavanserin metabolite AC-279 | t½ | **76 h** | 200 h | NUPLAZID label |

Compensating changes kept downstream effects constant where the original
calibration was sound: `KLD2DA` was scaled by 1/1.54 with `CLLD`, and `POTMET`
by the change in metabolite accumulation (5-HT2A occupancy 0.896 and QTc
+7.8 ms unchanged).

### 2.4 The equilibrium claim in the header was not true

Header item 13 said `$MAIN` "places every fast state on its own equilibrium".
It did so for six states. In the first 30 days of every scenario, with no drug:

| State | v1 initial | where it went | v1.1 initial |
|---|---|---|---|
| interstitial seed | 0.020 | 0.0019 | 0.0019 |
| microglial activation | 0.15 | 0.005 | 0.0046 |
| GCase | 1.00 | 0.86 | 0.86 |
| VH burden | 0.30 | 0.79 (→ 1.9 at y1) | 0.98 |
| D2 density | 1.00 | 1.05 | 1.18 |

The attention-drive Newton solve also used `EDSS_0` and `AUTS_0` before they
were overwritten, so it solved for a different patient from the one simulated.
v1.1 places all fifteen fast states (check A3: maximum 7-day drift 4.3% across
three phenotypes).

### 2.5 A healthy brain developed Lewy body disease

With every seed pool set to zero, primary nucleation (`KNUC1` = 1.2e-5) alone
produced total fibril load 0.94 and MMSE 19 within ten years. Lowering it 100-
fold leaves the DLB trajectory unchanged to the first decimal (secondary
nucleation dominates once seeds exist) and makes a seed-free, tau-free brain
stable (A4: fibril 0.02; A5: MMSE −0.02 over 10 y).

### 2.6 Random effects leaked into two comparisons

* `responder_rates()` simulated placebo and levodopa with independently drawn
  ETAs, so every "responder" compared two different virtual people. v1 reported
  this as a negative result, 48.0% vs 48.2%, and warned not to cite it. With the
  same patients in both arms: **DLB 7.8% vs PD-dementia 30.2%**.
* The Shiny app simulated with `$OMEGA` live, so the "treated" and "untreated"
  curves were two different random patients on every click.

### 2.7 The neuroleptic-sensitivity tab showed no phenotype contrast

Tab 6 built parameters with `c(build_param(), list(PHENO = ph))`. That appends a
second `PHENO` after the one already in the list, `param()` keeps the first, and
all three curves were the sidebar phenotype. The tab whose purpose is to show
DLB/PDD versus AD under identical risperidone exposure therefore showed three
copies of DLB (reserve ~0.3 for "AD"). Now uses `modifyList` and `zero_re`:
AD reserve 0.76, sensitivity index 0.006.

### 2.8 References: no PMIDs, five invented titles

Every one of the 154 links was a PubMed *search URL*; the file explained that
fixed PMIDs were deliberately avoided. All were resolved by title against
E-utilities. Five cited titles do not exist in PubMed and were replaced with
real papers on the same point (#52 BuChE neurobiology, #64 5-HT2A and
hallucinations, #86 retinal OCT in DLB, #115 memantine meta-analysis, #138
anticholinergic burden). #153 (not PubMed-indexed) was replaced. Four titles
were mis-quoted (#11, #135, #147, #154). Four calibration sources were added
(#155–158). The "what the literature does not support" section still claimed an
ambroxol *deadline* that the model file had already withdrawn; corrected.

### 2.9 Map

Four chained edges (`A -> B -> C [arrowhead=tee]`) applied the inhibition
arrowhead to both links, drawing microglia as inhibiting C1q, ACh as inhibiting
M2, the sublaterodorsal nucleus as inhibiting GiV and the antibody as inhibiting
its own target engagement. Split into activating + inhibiting edges. Added the
v1.1 brainstem → nbM loss path.

### 2.10 Half of structural commitment (1) is not true

The model header has claimed since v1 that **one** term,

```c
UPCAP = exp(-KSUPP * OLIG_limbic)
```

produces **both** the blunted levodopa response **and** the neuroleptic
sensitivity, "without either being coded". The neuroleptic half is one of the
most impressive things in this model. The levodopa half does not survive being
measured. Setting `KSUPP` to 0 and re-running, on the recalibrated v1.1 model:

| | `KSUPP` = 3.20 | `KSUPP` = 0 | claim holds? |
|---|---|---|---|
| neuroleptic-sensitivity index | **0.501** | 0.280 | ✅ yes |
| levodopa ΔMDS-UPDRS III | **−5.03 pts** | −2.47 pts | ❌ **sign reversed** |

Removing the limbic suppression makes levodopa work **less**, not more. The
reason is structural: `UPCAP` multiplies `DADRIVE`, and `DADRIVE` reaches
`MOTTGT` through a saturating Hill, so a patient whose `UPCAP` is intact
already sits on the flat part of that sigmoid where the same increment of
dopamine buys fewer motor points. What actually blunts levodopa in this model
is `MOTNDA*(FIBN + 0.5*FIBL)` — the non-dopaminergic axial burden no
dopaminergic drug can reach. That is what the `MOTTGT` comment says, and it is
right; the header was wrong.

After the v1.1 recalibration the DLB / PD-dementia levodopa contrast is
**−18.5% vs −18.1%**, i.e. gone. "Levodopa works worse in DLB than in PD" is
not an output of this model and should not be presented as one. The header and
the `$ODE` comment now say this, and checks `E13`, `F9`, `F10` hold the
conclusion in place.

---

## 3. Calibration (dlb_checks.R → dlb_check_results.csv)

62/66 pass (C7, C8, E13, F10 are recorded misses). Selected rows:

| ID | Kind | Check | Model | Target |
|---|---|---|---|---|
| C2 | FIT | DLB MMSE decline, years 0–3 | 2.03 /yr | 1.5–3.0 (Kramberger 2.1) |
| C4 | FIT | PDD MMSE decline | 1.19 /yr | 1.0–2.6 (Kramberger 1.8) |
| C5 | HELD OUT | AD MMSE decline | 1.37 /yr | 1.0–3.0 (Kramberger 1.6) |
| C6 | FIT | DLB median survival | 4.13 y | 3.0–5.5 (Mueller 4.11) |
| **C7** | HELD OUT | AD − DLB survival | **3.4 y** | 0.5–3.0 (Mueller 1.6) — **miss** |
| **C8** | HELD OUT | AD median survival | **7.6 y** | 4–7 (Mueller 5.66) — **miss** |
| C9–C14 | HELD OUT | MIBG, DaTSCAN, EEG separate DLB from AD | all in range | consensus criteria |
| D1 | FIT | donepezil ΔMMSE 12 wk | +1.64 | 0.67–2.34 |
| D5 | HELD OUT | donepezil response DLB / AD | 1.45 | > 1 |
| D9–D11 | FIT/HELD OUT | risperidone sensitivity DLB / AD / PDD | 0.46 / 0.006 / 0.53 | McKeith 1992; Aarsland 2005 |
| D15 | HELD OUT | levodopa responders PDD − DLB | +22 points | Molloy 2006: fewer in DLB |
| D17 | HELD OUT | zonisamide ΔUPDRS-III 12 wk | −3.2 | Murata 2020: about −2 to −3 |
| D19 | HELD OUT | anti-α-syn mAb ΔMMSE 1 y | +0.04 | PASADENA/SPARK null |

The two misses share one cause: the hazard has no AD-specific term, and AD
patients in the model decline slowly enough that their hazard stays low.
Fitting it would add a parameter for a comparator arm, so it was recorded, not
tuned.

## 4. Shiny

`shiny::testServer` with four input configurations (untreated DLB; DLB on all
twelve treatments; PDD on donepezil + quetiapine; AD on rivastigmine +
risperidone without reference arm), forcing all 22 outputs, plus the
23-scenario comparison tab once: 82/82 rendered. In headless Chromium all 11 tabs
rendered with 0 Shiny output errors (one 404 for a favicon). Under a non-UTF-8
R locale the Korean `selectInput` labels display as `<U+…>` escapes; launching
R with `LANG=C.UTF-8` fixes it (an environment issue, not a code defect).

## 5. Remaining limitations

* Rivastigmine still beats donepezil (+2.20 vs +1.64) through BuChE
  co-inhibition; no head-to-head DLB trial exists.
* Visual-hallucination burden crosses 5 at day 905, later than clinical
  experience.
* MDS-UPDRS III progression (+7.9/yr) is not calibrated against a verified DLB
  motor-progression anchor. The chord also hides the shape: the year-1→2
  increment is **+12.1 points**, above the +5 to +9 band usually quoted for
  Lewy-body parkinsonism, and the 8-year plateau is **58**, against
  cross-sectional advanced-DLB values of 30–50. A `MOTNDA` sweep (16 → 13 → 10
  → 8) run in the second validation session moves the plateau 58 → 49 but
  leaves the worst single-year increment at 10.5, while dropping the
  diagnosis-time score to 13.8. The cause is therefore the **dopaminergic Hill**
  (`K50M` = 0.155, `HMOT` = 2.2) turning the `DADRIVE` collapse into a near-step,
  not the axial term. Fixing it means re-tuning the SNc loss rate and the Hill
  together, which would move the DaTSCAN and survival anchors — out of scope
  for a validation pass, recorded rather than patched.
* CAF has a floor of 3.0 even in a healthy brain.
* The AD arm's survival is too long (C7, C8).
