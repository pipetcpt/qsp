# Atopic dermatitis QSP model — independent validation B (report)

> A second scheduled session validated and rebuilt the same v1 on the same day and merged first; its v2 is the primary model in [`../`](../ad_validation_report.md). This report describes the other, independent rebuild in this folder. The comparison of the two is in [README.md](README.md).

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1.0 (2026-06; 20 compartments, days) → **v2.0** (24 ODE states, time in hours; rebuilt) |
| Verdict | **FAIL → PASS with recorded misses (v2).** v1 could not be loaded; patched, the untreated patient had no steady state (EASI 29 → 4,991) and drug effects were either absent or total. v2 passes 76/107 checks: 15/15 fitted, 3/3 structural and 58/89 held-out. The 31 held-out misses fall into five groups listed in §5. Shiny: 50/50 forced renders under 4 input sets; 9 tabs, 9 plots, 0 errors in Chromium. References: 54/54 PMIDs verified (v1: 15/52). |

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript ad_mrgsolve_model.R` on v1, then patched until it ran. | `mcode()` failed: every compartment declared in both `$CMT` and `$INIT`, and `EASI` (a compartment) listed in `$CAPTURE`. Patched, the C++ build failed on `capture a, b, c` in `$TABLE`. Patched again, the scenario runner crashed (`c(NULL, ev)` is not an event object). |
| ODEs | Ran the patched v1 for all six scenarios. | No steady state: untreated EASI rose from 29 to 1,310 at day 28 and 4,991 at day 364 (the scale ends at 72), eosinophils +1,457 %, IgE 2,000 → 56,000 IU/mL, TARC +257 %. Every production term was a constant that did not balance its loss term at the stated baseline. |
| PK/PD | Same runs. | Dupilumab Ctrough 58 µg/mL (label 73) with IL-4Rα occupancy 100 % from day 1, yet EASI 29.2 and itch 10/10 at week 16. Upadacitinib IC50 was 0.045 ng/mL (an enzyme Ki in nM read as plasma ng/mL), so JAK1 was 97 % blocked all day and EASI fell to 0.5. Nemolizumab cut itch to 0.7 while EASI rose to 4,951. The `DUP_on/UPA_on/NEMO_on` flags were never used. Nemolizumab was dosed 60 mg Q4W without a load (label: 60 mg load, 30 mg Q4W). |
| Endpoints | Same runs. | One deterministic patient, so EASI-75 and IGA 0/1 were 0 % or 100 % in every arm. IGA was a fixed EASI band; the NRS was capped at 10 at baseline. The README's week-16 numbers were not model outputs. |
| Shiny | Read and ran v1. | The app embedded a second, different copy of the model and needed `shinydashboard`, `plotly` and `DT`. |
| Map | Checked direction, inhibition semantics and labels. | `splines=ortho` (edge labels not drawn); the IL-4 receptor JAKs were swapped (type I is JAK1/JAK3, type II is JAK1/TYK2); tralokinumab was drawn as blocking IL-13Rα1 and lebrikizumab/nemolizumab as activating their targets; STAT6 → filaggrin used a normal arrowhead; TARC was drawn as secreted by Th2 cells; "Measure Up" was labelled as a lebrikizumab trial; cendakimab was called an oral anti-IL-13Rα1 drug. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | 15/52 correct. 37 pointed at other papers or did not match the citation (e.g. #12 "IL-12 family" in an AD Th2 section, #18 a T-lymphocyte review, the ADvocate and nemolizumab phase 3 PMIDs were off by one, the QSP-modelling entries were fabricated). |

## 2. Defects found in v1

1. Not loadable (compartments in `$CMT` and `$INIT`, a compartment in `$CAPTURE`) and not compilable (`capture a, b, c`); the scenario runner crashed.
2. No steady state: untreated EASI 29 → 4,991 on a 0–72 scale; eosinophils, IgE and TARC grew without bound.
3. Dupilumab had full receptor occupancy and no clinical effect; upadacitinib potency was off by ~3 orders of magnitude and cleared every patient; nemolizumab removed itch while the skin worsened.
4. No variability, so every responder rate was 0 or 100 %; no placebo response; TCS was a constant multiplier on STAT6.
5. The Shiny app ran a different model; README results were invented.
6. Map: swapped JAK pairs, drug inhibitions drawn as activation, labels not rendered.
7. 37/52 references wrong.

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time | Hours. Antibody PK per day ÷ 24; disease turnover as half-lives in days. | — |
| Dupilumab | 2-cmt, F 0.643, ka 0.307/d, Vc 2.74 L, linear CL 0.120 L/d (fitted to Ctrough 73.3 µg/mL) + Michaelis–Menten target-mediated elimination (Vm 1.07 mg/L/d, Km 0.01 mg/L). | Kovalenko 2020; label |
| Tralokinumab / lebrikizumab / nemolizumab | 2-cmt / 1-cmt / 1-cmt with label F, CL and half-life; label regimens including loading doses. | Soehoel 2022; labels; Saito 2017 |
| Upadacitinib / abrocitinib | 1-cmt oral, hourly profiles (Tmax 4 h / 1.4 h). | Nader 2020; Wojciechowski 2022 (order of magnitude) |
| Target engagement | Algebraic Emax on plasma concentration: IL-4Rα block, IL-13 neutralised (both IL-13 antibodies combine), IL-31RA block, JAK1 block (upadacitinib and abrocitinib compete additively). Potencies fitted, one trial arm each. | — |
| Disease core | Exact fixed point (every disease state = 1 untreated; drift 0 over 10 years). TH2 and TH22 pools driven by a fixed antigen/TRM drive (70 %) plus alarmins from barrier and lesion; 50 % of Th2 maintenance needs autocrine IL-4Rα/STAT6 signalling. Lesion drive = 0.8 × immune [type-2, IL-31, non-type-2] + 0.2 × scratching. Barrier deficit = intrinsic (FLG) + IL-4/IL-13 + scratching. Itch = residual + IL-31 + neuronal IL-4Rα/JAK1 + lesion. | Gittler 2012; Tsoi 2019; Howell 2007; Kim 2008; Oetjen 2017; Guttman-Yassky 2019 |
| Signals | T2 = TH2 · [0.05 IL-4 + 0.95 IL-13 · (1 − N13)] · (1 − R4) · (1 − J); IL-31 = TH2 · (1 − R31) · (1 − J); non-type-2 = TH22 · (1 − 0.5 J) (IL-22/IFN are JAK-dependent, IL-17/TNF/IL-1 are not). | — |
| Biomarkers | Serum TARC tracks T2^0.2 · lesion^0.8; total IgE falls with a 120-day plasma-cell half-life; eosinophils = IL-5-driven production ÷ (50 % IL-13/eotaxin-3-dependent tissue homing), which gives the transient rise under IL-4Rα or IL-13 blockade. | Thijs 2015; Wollenberg 2020 |
| Placebo / TCS | Individual Beta-distributed placebo/emollient and TCS responses that reduce lesion and cytokine drive (half-time 14 and 5 days). | — |
| Virtual trial | 400 patients per arm per trial; between-patient type-2 share (logit SD 2), placebo and TCS response, antibody and JAK potency, clearance, baseline EASI (log-normal, ≥ 16) and NRS, IGA threshold, EASI and NRS measurement noise. EASI-75, IGA 0/1 and itch ≥ 4-point gain counted per patient. 20 trials, 52 arms. | — |
| Driver | `ad_run`, `ad_events`, `ad_vpop`, `ad_arm`, `ad_trial`, `ad_scenarios` (11), `ad_validate`; script entry writes `ad_calibration.csv`, `ad_scenarios.csv`, `ad_validation_output.txt`. | — |

### Calibration procedure

Fifteen quantities were fitted, each to one target, by sequential root-finding on common random numbers (n = 400), iterated until stable: dupilumab linear CL (label trough), placebo response (SOLO 1 placebo EASI-75), type-2 share median (SOLO 1 dupilumab EASI-75), IGA threshold (SOLO 1 dupilumab IGA), dupilumab potency (Thaçi 2016, 100 mg Q4W), residual itch (SOLO 1 itch), TCS effect (CHRONOS placebo + TCS), upadacitinib potency (Measure Up 1, 15 mg), abrocitinib potency (JADE MONO-1, 200 mg), tralokinumab potency (ECZTRA 1), lebrikizumab potency (phase 2b, 125 mg Q4W), IL-31 share (Kabashima 2020, nemolizumab − placebo EASI % change), lesion half-life (Heads Up upadacitinib week 2), itch half-life (Heads Up upadacitinib week 1). Nemolizumab IC50 was set by hand so that 0.1 mg/kg Q4W is sub-maximal (Ruzicka 2017); that check is tagged "fitted (by hand)".

Four structural changes were made after seeing calibration results, and are disclosed here: (1) the IL-13 share of skin type-2 signalling was raised from 0.85 to 0.95 because no IL-13-only block could approach the anti-IL-13 trial responses; (2) a direct scratch → lesion term (20 %) and autocrine IL-4Rα maintenance of the Th2 pool (50 %) were added because, without them, nemolizumab had no effect on EASI and dupilumab no effect on IL-31; (3) the individual type-2 share was being clipped at 0.999 when the IL-31 share was large — a coding error, fixed; (4) three sets of variability assumptions (placebo Beta concentration 0.8 or 2.0, IGA threshold exponent 0.5 or 1.0, JAK-dependent non-type-2 share 0.5 or 0.8 with JAK potency SD 0.8 or 0.5) were each fully refitted; the set kept (0.8 / 0.5 / 0.5 / 0.8) passed the most held-out checks (76 vs 71 and 68). Because held-out pass counts guided that choice, the held-out results are not fully independent of model selection.

## 4. Key v2 results

- **Structure.** Untreated drift 0 over 10 years. PK: dupilumab QW trough 187 µg/mL (label 173–193), 600 mg Cmax 71 µg/mL on day 5.5 (70 ± 24), 9.4 weeks from the last dose to below LLOQ (10–13); tralokinumab trough 95 µg/mL (98 ± 41); upadacitinib Tmax 4 h, abrocitinib 1.4 h.
- **Dupilumab.** SOLO 1 EASI-75 50 % (51), IGA 36 % (38), itch 37 % (41), EASI −70 % (−72); SOLO 2 47/36 % (44/36); weekly dosing adds nothing (IGA 36 vs 37 %). Thaçi dose-ranging: 300 mg Q4W to QW all −69 % (−64 to −74); 100 mg Q4W −45 % (fitted). Heads Up dupilumab arm 59 % (61), week-1 itch −9.7 % (−8.8). CHRONOS + TCS 62 % (69 Q2W, 64 QW).
- **JAK1.** Measure Up 1: upadacitinib 15/30 mg EASI-75 72/79 % (70/80), IGA 52/59 % (48/62). JADE MONO-1/2: abrocitinib 200 mg 63/66 % (63/61). JADE COMPARE + TCS: abrocitinib 200 mg 76 % (70), dupilumab 64 % (58), placebo 26 % (27).
- **IL-13 and IL-31.** ECZTRA 1 tralokinumab 24 % (25), IGA 20 % (16), ECZTRA 2 IGA 22 % (22). Lebrikizumab dose-ranging −62/−65/−68 % (−62/−69/−72). Kabashima 2020: −49 % vs −36 % (−46 vs −33); Ruzicka 2017 0.5 and 2.0 mg/kg: −37/−40 % (−42/−41).
- **Biomarkers.** Dupilumab: TARC −92 % and IgE −48 % at week 16; eosinophils +31 % at week 4 (peak ~+49 % at week 2) and −18 % at week 16.
- **Scenarios at week 16 (n = 300, `ad_scenarios.csv`).** EASI-75: placebo 13 %, TCS 22 %, dupilumab 55 %, dupilumab + TCS 62 %, tralokinumab 27 %, lebrikizumab 48 %, nemolizumab + TCS 25 % (itch ≥ 4-point 44 %), upadacitinib 15/30 mg 74/81 %, abrocitinib 200 mg 68 %.

## 5. Remaining misses (31 held-out) and limits

| Group | Checks missed | Model vs observed | Interpretation |
|---|---|---|---|
| Anti-IL-13 phase 3 responses | ADvocate 1/2 EASI-75 and ADvocate 1 IGA; ECZTRA 2 EASI-75; ECZTRA 3 both arms | Lebrikizumab 43/40 % vs 59/52 %; tralokinumab 27 % vs 33 %, + TCS 41 % vs 56 % | In the trials an IL-13-only antibody matched dupilumab; in the model IL-13 blockade is a subset of IL-4Rα blockade and cannot exceed it. Cross-trial differences (adolescents, placebo 16–18 %) explain part. Lebrikizumab potency was taken from dose-ranging, not from ADvocate. |
| Nemolizumab | ARCADIA 1/2 EASI-75 and IGA (4); Ruzicka 2017 itch at 0.5 and 2.0 mg/kg; Kabashima 2020 itch | ARCADIA 28 % vs 44 %; Ruzicka itch −47/−53 % vs −60/−63 %; Kabashima itch −57 % vs −43 % | The phase 2/3 trials disagree: a modest mean-EASI effect (Kabashima, Ruzicka; fitted) predicts a small EASI-75 gain, while ARCADIA showed +15 points; itch effects differ in the opposite direction between Ruzicka and Kabashima. No single IL-31 share fits all three. |
| JAK1 dose-response and cross-trial | Measure Up 2 (4 of 5); Heads Up upadacitinib 82 vs 71 %; abrocitinib 100 mg in MONO-1/2 and COMPARE (4); MONO-2 abrocitinib 200 mg IGA and both itch arms | Abrocitinib 100 mg 51–57 % vs 40–45 %; MU2 upadacitinib 15 mg 69 % vs 60 % | The model fits Measure Up 1 and JADE MONO-1 but the abrocitinib dose-response is too flat (100 mg too effective) and Measure Up 2 / Heads Up responses were lower than Measure Up 1. The abrocitinib PK is an order-of-magnitude assumption; a refit with steeper JAK potency variability made upadacitinib too steep instead. |
| IGA in placebo and combination arms | CHRONOS placebo IGA; COMPARE abrocitinib 200 mg and dupilumab IGA (the Measure Up 2 placebo IGA miss is counted in the JAK row) | e.g. CHRONOS placebo 20 % vs 12 %; COMPARE dupilumab 50 % vs 37 % | IGA 0/1 is read from EASI with an individual threshold; real IGA weighs lesion character and is harder to reach under TCS and placebo than EASI-75. |
| Kinetics and placebo % change | Heads Up dupilumab EASI-75 at week 2; SOLO 1 and lebrikizumab phase 2b placebo EASI % change | Dupilumab week 2: 7.5 % vs 17.4 %; placebo −25/−27 % vs −38/−41 % | The dupilumab skin response depends on Th2-pool turnover (14-day half-life, assumed) and is too slow at week 2 (week-1 itch, held out, matches). The placebo distribution chosen to match responder rates gives a mean % change that is too small; trials report least-squares means after rescue imputation, which the model does not simulate. |

Other limits: rescue medication and dropout are not simulated (trials count them as non-response); topical calcineurin inhibitors, cyclosporine, baricitinib, ruxolitinib cream and the atopic march are map-only; the disease is a 16–52-week model with no flare/remission cycling beyond drug withdrawal; adolescents and Asian populations are not distinguished; the structural weights marked `[ASSUMED]` in the code (antigen drive, alarmin/barrier shares, itch shares, turnover half-lives) are not identifiable from these trials.

## 6. Shiny app

v2 sources `ad_mrgsolve_model.R` (single source of truth) and needs only shiny, ggplot2, dplyr and mrgsolve. Nine tabs: patient profile, PK and target engagement, disease mechanism, clinical endpoints, scenario comparison (virtual population), biomarkers, virtual trial (any of the 20 trials, model vs observed), validation table, about. `testServer`: 50/50 forced renders under 4 input sets (including a two-drug combination and drug withdrawal). Chromium: 9 tabs opened, 9 plots, 0 output errors, 0 page errors.

## 7. Map

Corrected and re-rendered (`ad_qsp_model.svg`; the PNG is not duplicated in this folder): `splines=true` so edge labels are drawn; tee arrowheads for every drug blockade (dupilumab ⊣ IL-4Rα, tralokinumab and lebrikizumab ⊣ IL-13 with their different binding modes, nemolizumab ⊣ IL-31RA, JAK1 inhibitors ⊣ both receptor JAK pairs) and for STAT6 ⊣ filaggrin/loricrin; type I (JAK1/JAK3) and type II (JAK1/TYK2) receptors corrected; TARC produced by keratinocytes and dendritic cells; trial notes relabelled; cendakimab and TYK2 marked map-only; a 14th cluster shows the 24 ODE states and how they connect. 164 nodes, 14 clusters, 209 edges.

## 8. References

Rebuilt from PubMed records: 54 entries in 11 sections, each annotated with where it is used (fit or held-out). `python3 scripts/validate_refs.py atopic-dermatitis/ad_references.md` → 54/54 verified.

## Full check list

See [ad_calibration.csv](ad_calibration.csv) (107 rows: area, check, model value, acceptance range, result, type, source) and [ad_validation_output.txt](ad_validation_output.txt). Acceptance ranges for proportions are the binomial 95 % half-width for the trial arm size (minimum ±5 points); mean % changes ±10 points.
