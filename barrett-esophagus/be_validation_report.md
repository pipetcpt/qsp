# Barrett's Esophagus QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8.0 `testServer` + headless Chromium (Playwright), Graphviz 2.42, PubMed E-utilities |
| Model version | v1.0 (32 compartments, never compiled) → **v2.0** (30 ODE states, time in days; rebuilt) |
| Verdict | **FAIL → PASS (v2), 60/63 checks.** v1 was raw mrgsolve code saved as `.R` (`source()` failed) and did not compile. Patched until it ran, every arm, including the best chemoprevention arm, grew a full invasive cancer (EAC burden at its carrying capacity of 100 by year 10), untreated NDBE progressed to EAC at ~0.7 %/y (it claimed 0.12 %/y), and the antireflux-surgery arm returned NaN. Its AspECT "hazard ratios" 0.73 / 0.93 / 0.59 were the trial's time ratios (1.27 / 1.24 / 1.59, a composite that includes all-cause death) read the wrong way, and its central claim that PPIs do not lower bile reflux contradicts Champion 1994, which it cited. v2 passes 60/63 checks (4 structural, 18 fitted, 32 held-out, 4 PK, 5 falsifiers); the three misses are held-out and recorded below. Shiny: 68/70 renders under 5 input sets (the other 2 are the intended "select a drug" message), all 8 tabs viewed in Chromium with no output errors. References: 60/60 PMIDs verified (v1: 56/74). |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source("be_mrgsolve_model.R")`, then `mread()` on the same text as a `.cpp`. | `source()` failed at line 89 (`[PROB]`: the file was mrgsolve code, not R). `mread()` failed: `$ODE` assigned to a compartment (`if (EAC < 0) EAC = 0;`). The scenario helpers existed only as `##` comments. After removing the assignment, the 10 documented scenarios ran. |
| ODEs | Patched v1 run for 10 years. | Physiology (AET, injury, inflammation, Ki-67, CDX2) was a steady state, but the clonal fractions were not: untreated, p16-null went 0.45 → 0.68, the "TP53 fraction of the dysplastic pool" 0.05 → 0.85 and the composite hazard 0.3 → 3.1 %/y. `EAC` was seeded by any positive transition flux and then grew logistically at 0.008/day, so **all 10 arms ended with EAC burden 100 (the cap)**. Clone fractions of one segment were used directly as patient-level hazards. The surgery arm produced NaN after its hard switch at day 365. |
| Calibration claims | Patched v1 compared with the numbers it reported. | NDBE, no therapy: EAC 6.7 % and HGD/EAC 21.9 % at 10 years (0.7 %/y EAC; v1 claimed 0.12 %/y). The "AspECT HR 0.73 / 0.93 / 0.59" targets are time ratios inverted, for an endpoint dominated by death. The PPI dose unit (1 au = 20 mg) made 40 mg BID two 2-au doses at ii 0.5 — that was correct — but no PK quantity was in physical units, so no PK check was possible. |
| Pharmacology | Read against sources. | Bile reflux was set to be untouched by acid suppression and a pH-dependent bile-toxicity amplifier was added to make PPIs weaker; Champion 1994 (cited by v1) shows omeprazole lowering bile reflux 32.8 → 4.7 %. UDCA, baclofen and alginate had effects with no supporting trial in BE. |
| Calibration (v2) | 63 checks in `be_validate()` → `be_calibration.csv`. | **60/63 pass.** |
| Shiny | All 14 outputs forced under 5 input sets (NDBE on standard PPI; confirmed LGD, female smoker, PM, high-dose PPI + aspirin + 4 RFA + gastrin hypothesis; HGD with IMC on vonoprazan with EMR + 3 RFA; untreated SSBE with surgery; elderly HGD, high frailty, 5 RFA) in `testServer`; app launched and all 8 tabs opened in Chromium, population button pressed. | v1 needed shinydashboard and DT and loaded the uncompilable model. v2 sources the model file and uses base shiny + ggplot2. 68/70 renders; the 2 non-renders are the PK tab's intended message when no drug is selected. 0 output errors in the browser; the one console 404 is the favicon. |
| Map | Redrawn for the v2 equations. The old map showed UDCA, baclofen, alginate, p16/TP53/aneuploidy clone states, Ki-67 and CDX2 drive as modelled quantities. | **125 nodes, 11 clusters, 160 edges.** All 30 ODE states have double borders (checked against `$CMT` with a script); tee arrowheads mark inhibition or removal; dashed grey marks context not in the equations (metaplasia biology and clonal genomics are context in v2). |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`). | v1: 56/74 correct. Wrong PMIDs included AspECT (pointed at "Primary brain tumours in adults"), Cotton 2018, Krishnamoorthi 2018, Pohl 2016, Killcoyne 2020 and BEST3; two entries had no title, and "Singh S 2014" pointed to a statin meta-analysis where the PPI one was meant. Rebuilt: **60/60 correct**, each annotated with where it is used. |

---

## 2. Defects found in v1

1. Not valid R (`source()` fails), did not compile (assignment to a compartment in `$ODE`); scenarios existed only as comments.
2. Every patient, in every arm, developed a full invasive cancer by year 10 (logistic EAC growth seeded by any flux).
3. Untreated NDBE progressed about 6× faster than the rate it claimed to reproduce; the clonal state had no steady state.
4. AspECT time ratios (composite including all-cause death) were inverted and used as hazard-ratio targets; the AspECT PMID was wrong.
5. The central mechanism (PPIs leave bile reflux untouched) contradicts the cited physiology.
6. PK in arbitrary units, so no PK/pH calibration was possible; the surgery arm returned NaN.

---

## 3. What v2 changed

| Item | v2 | Source |
|---|---|---|
| Time and structure | Days. Three layers in one ODE system: drug PK/PD, reflux physiology, histology. For long runs, drug effects are computed from a 10-day explicit-dosing run of the same model and passed as day-averaged parameters (`PKMODE = 0`). | — |
| Esomeprazole | Oral (F 0.89, ka 1/h), V 16 L, CL 9 L/h × CYP2C19 multiplier (UM 1.6, NM 1, IM 0.55, PM 0.2). Covalent inactivation of the active (PPI-accessible) pump pool only; resting pumps are recruited (KX 2.86/d); pumps resynthesised with t½ 54 h. | Andersson 2001; Shin 2008; Katz 2004; Röhss 2002 |
| Vonoprazan | ka 1.4/h, V 1000 L, CL 80 L/h (t½ 8.7 h); reversible block through a slow effect compartment (IC50 1.95 ng/mL). | Jenkins 2015 |
| Intragastric pH | pH>4 = 1/(1 + (acid output/A50)^1.91), with 12 % pH>4 untreated. | Katz 2004 |
| Reflux | Oesophageal acid exposure = AET0 × acidity^(1+β); bile reflux = DGER0 × acidity^β with β = 1.82 (refluxate volume falls with gastric acidity). Fundoplication lowers both by 85 % (assumption). | Champion 1994; Spechler 2006 |
| Mucosa | Injury = 0.65 acid + 0.35 bile (t½ 3 d) → inflammation (t½ 14 d) → PGE2 = (0.4 + 0.6 × inflammation) × COX activity. Aspirin acetylates mucosal COX irreversibly (resynthesis 1/d; ~50 % inhibition at 325 mg, assumption). Gastrin rises up to 4× with suppression (assumption); its trophic effect is off by default (`KAPG`). | Souza 2009; Falk 2012; Lundell 2015; Haigh 2003 |
| Progression drive | D = 0.10 + 0.45 × inflammation + 0.45 × PGE2 (1 for the untreated reference patient). | Singh 2014; Zhang 2014 |
| Histology | Patient-level probabilities: NDBE ⇄ LGD → HGD → intramucosal cancer → invasive, plus LGD → cancer (fast progressors) and NDBE → HGD. Forward rates × D × risk multiplier (male 2.16, smoking 1.47, age 1.03/y, length 1.25/cm, lognormal frailty sd 0.8). Patients enrolled because they have LGD are a size-biased sample of frailty. | Krishnamoorthi 2018; Duits 2015; Rastogi 2008; Hvid-Jensen 2011; Anaparthy 2013 |
| Endoscopic therapy | Each RFA session clears metaplasia (to early remission) and destroys dysplastic clones (to NDBE); HGD is 0.66× as sensitive. EMR removes a visible HGD/IMC lesion. Early remission recurs or matures to stable remission; recurrence rises with reflux inflammation. Stricture per session. | Shaheen 2009; Phoa 2014; Qumseya 2016; Sawas 2018; Krishnan 2012 |
| Population | Sex, age, smoking, segment length, AET0, DGER0, frailty, CYP2C19 phenotype (30/40/27/3 % UM-RM/NM/IM/PM), PPI responsiveness. | CPIC 2021 |

---

## 4. Key v2 results (full table: `be_calibration.csv`)

| Target | Source | Published | Model |
|---|---|---|---|
| Esomeprazole pH>4: 40 mg QD / 20 mg BID / 40 mg BID (day 5) | Katz 2004 | 59.2 / 73.0 / 80.1 % | 64.6 / 69.8 / 76.6 % (fitted) |
| Esomeprazole 40 mg QD day 1 | Röhss 2002 | 48.6 % | 45.5 % |
| Vonoprazan 40 mg / 20 mg QD | Jenkins 2015; Kagami 2016 | 93.2 % / 95 % (Japanese) | 93.2 % (fitted) / 81.5 % |
| Bile and acid reflux on PPI BID (ratio on/off) | Champion 1994 | 0.14 / 0.06 | 0.14 (fitted) / 0.05 |
| NDBE on PPI: EAC per 1000 PY | Hvid-Jensen 2011 | 1.0 | 1.03 (fitted) |
| NDBE: HGD/EAC per year | Anaparthy 2013 | 0.67 % | 0.60 % (fitted) |
| Short vs long segment | Desai 2012 | 0.19 / 0.33 = 0.58 | 0.61 |
| Confirmed LGD: HGD/EAC per PY | Duits 2015 | 9.1 % | 8.3 % (fitted) |
| SURF control at 3 y: HGD/EAC / EAC / no dysplasia | Phoa 2014 | 26.5 / 8.8 / 27.9 % | 25.9 / 6.3 (fitted) / 42.2 % |
| HGD → EAC per 100 PY | Rastogi 2008 | 6.58 | 5.87 (fitted) |
| AIM RFA at 12 mo: CE-D LGD / HGD, CE-IM | Shaheen 2009 | 90.5 / 81.0 / 77.4 % | 93.2 / 81.8 / 71.5 % (fitted) |
| AIM sham: progression / cancer; RFA progression | Shaheen 2009 | 16.3 / 9.3 / 3.6 % | 11.1 / 4.4 / 3.4 % |
| Stricture after RFA | Qumseya 2016; AIM; SURF | 5.6 / 6.0 / 11.8 % | 5.6 % |
| IM recurrence years 1 / 2 / 3 after CE-IM | Sawas 2018 | 12 / 7 / 3 %/PY | 12.0 / 7.0 (fitted) / 4.4 |
| PPI vs none; aspirin on PPI | Singh 2014; Zhang 2014 | OR 0.29 (0.12–0.79); RR 0.63 | 0.36; 0.66 (fitted) |
| AspECT: high vs low PPI; aspirin; combination vs low alone (HGD/EAC risk ratios) | Jankowski 2018 | TR 1.27 / 1.24 / 1.59 (composite incl. death) | 0.70 / 0.66 / 0.44 |
| Antireflux surgery vs PPI in BE | Maret-Ouda 2016 | IRR 0.46 (0.20–1.08) | 1.05 |
| PGE2 fall with aspirin 325 / 81 vs placebo arm (ratio of falls) | Falk 2012 | 2.6 / 1.8 | 4.9 / 3.0 |

Reference patient (male, 60 y, non-smoker, NDBE 3 cm, 10 years): HGD/EAC 9.2 % untreated, 3.2 % on esomeprazole 20 mg QD, 2.2 % on 40 mg BID, 1.3 % on 40 mg BID + aspirin, 2.1 % on vonoprazan 20 mg. Confirmed LGD (4 cm) on 40 mg BID: 25.7 % untreated by ablation vs 4.0 % with four RFA sessions (CE-IM 53 % at 10 years after recurrence). HGD under surveillance: EAC 37.9 % at 10 years.

---

## 5. Misses, weak spots and limitations

1. **SURF ablation arm durability (2 misses).** At 3 years the model gives CE-IM 63 % (SURF 88.2 %) and HGD/EAC 5.2 % (SURF 1.5 %). The model applies AIM-fitted recurrence after a fixed 4-session course and has no touch-up ablation for recurrent IM during follow-up, which SURF allowed; progression in the model also happens in the months before ablation is complete in high-frailty LGD patients.
2. **Persistent abnormal acid exposure on high-dose PPI (1 miss).** Spechler 2006 found AET > 5 % in 16–23 % of long-segment BE patients on 40 mg BID; the model gives 0.3 %. The model has no nocturnal acid breakthrough and treats oesophageal acid exposure as a smooth function of daily-mean gastric acidity, so it cannot produce a subgroup with large residual reflux.
3. **Weak spots that pass.** Esomeprazole 40 mg QD pH>4 is at the upper edge of the Katz CI (64.6 vs 53.7–64.7 %) and 40 mg BID at the lower end, because one parameter set has to fit QD, BID and day-1 accumulation; vonoprazan 20 mg (81.5 %) is low against Japanese data (95 %). Antireflux surgery comes out equal to PPI (1.05) rather than better (0.46, CI 0.20–1.08): the 85 % reduction in acid and bile reflux after surgery is an assumption. The aspirin effect on tissue PGE2 relative to esomeprazole alone is larger than in Falk 2012 (ratios 4.9 and 3.0 vs 2.6 and 1.8). AspECT is checked only as HGD/EAC risk ratios within bands that the composite endpoint allows; the abstract does not separate deaths from neoplasia.
4. **Fitted rates are not unique.** When fitted freely, NDBE → LGD went to zero; it was fixed at 0.01/y. The mechanistic drive weights (PHI, PSI) come from observational meta-analyses (confounded). Mucosal COX inhibition by aspirin, the gastrin rise, the surgery effect, IMC → invasive (0.5/y) and the recurrence dependence on inflammation are assumptions.
5. **Not modelled:** death from other causes (cumulative incidences are competing-risk free), surveillance and detection (incidence is true, not detected), metaplasia development and segment growth (segment length is a fixed covariate), clonal genomics (lumped into transition rates and frailty), UDCA, baclofen, alginate, statins and metformin.

---

## 6. Files

| File | Content |
|---|---|
| `be_mrgsolve_model.R` | v2 model, regimens, population, 11 scenarios and `be_validate()`; `Rscript be_mrgsolve_model.R` reruns everything (~35 s) |
| `be_calibration.csv` | 63 checks with model value, accepted range, type and source |
| `be_scenarios.csv` | 11 reference-patient scenarios over 10 years |
| `be_validation_output.txt` | console output of the validation run |
| `be_shiny_app.R` | dashboard (8 tabs) |
| `be_qsp_model.dot/.svg/.png` | mechanistic map v2 |
| `be_references.md` | 60 verified references |
