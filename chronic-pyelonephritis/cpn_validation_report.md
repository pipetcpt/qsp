# Chronic pyelonephritis QSP model — validation report

**Date (UTC):** 2026-12-15 · **Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Model:** `chronic-pyelonephritis/` · **Verdict:** FAIL → PASS (v2 rebuild; 60/64 checks pass, 4 held-out trial anchors missed)

Reproduce with (R 4.3.3, mrgsolve 2.0.1, shiny 1.8.0, Graphviz 2.43.0):

```bash
Rscript cpn_vp.R                      # virtual population + 18 trial anchors (~4 min)
CPN_FIT=TRUE Rscript cpn_vp.R         # also re-derives the three fitted parameters
Rscript cpn_validate.R                # 64 structural / PK / clinical / trial checks
Rscript cpn_shiny_test.R              # every Shiny output under testServer (66/66)
LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("cpn_shiny_app.R")'
python3 ../scripts/validate_refs.py cpn_references.md    # 65/65
dot -Tsvg cpn_qsp_model.dot -o cpn_qsp_model.svg
dot -Tpng -Gdpi=150 cpn_qsp_model.dot -o cpn_qsp_model.png
```

---

## 1. Summary

v1 never compiled, so none of the numbers in its README had ever been produced
by the model. Patched into a runnable state it was not a model of chronic
pyelonephritis at all: a kidney that was never infected scarred to the same
90 % as an infected one, an untreated infection cleared itself in three hours,
and complete cortical scarring cost 4.5 mL/min of GFR, so no arm could leave
CKD stage G1. A rebuild was the only option.

v2 is a 28-ODE model in days covering

- bladder bacteriuria and renal parenchymal burden as log10 CFU, with
  reflux-dependent ascension and an intracellular/biofilm reservoir;
- neutrophil and macrophage infiltration, IL-6 and CRP;
- TGF-β1 → myofibroblast → collagen → irreversible cortical scar;
- functional nephron mass with hyperfiltration, proteinuria, blood pressure and
  acute GFR loss;
- ciprofloxacin (2-compartment), trimethoprim and nitrofurantoin PK with
  separate plasma, kidney-tissue and bladder-urine concentrations;
- within-host selection of resistance, adaptive mucosal immunity, and a
  colonisation hazard that gives a recurrence-free probability.

The uninfected kidney is an exact fixed point of every state (drift 0 over
50 years, S2), including with VUR grade IV, diabetes and obstruction (S4). A
sterile compartment is absorbing — v1's bacteria grew back out of nothing.
Scar and nephron loss are irreversible by construction and collagen degradation
is MMP-limited.

## 2. What was wrong with v1

| # | Defect | Consequence |
|---|---|---|
| 1 | 12 compartments listed in `$CAPTURE` | `mcode()` failed — **the model had never run**, in the R file or in the Shiny app, which embedded a second copy of the same code |
| 2 | collagen → scar ran on a TGF-β1 that had a constant production term (`kTGFb1·0.5`) | with **no bacteria at all** TGF-β1 settled at 1.5, collagen at 3 and the scar reached its 90 % cap: a kidney that was never infected ended with exactly the same scar (0.8989) as the infected one |
| 3 | immune kill `0.5·(N−1)+0.3·(M−1)` reached ≈ 9 log10/**h** | untreated bacteria fell from 10⁶ to 10⁰·⁹ in three hours; antibiotics changed the burden curve by nothing |
| 4 | `GFR_target = GFR0·(1 − kGFR_scar/GFR0·Scar)` with `kGFR_scar = 5` | total scarring cost 4.5 mL/min; GFR 100 → 95.5 after a year; CKD stage never moved |
| 5 | `dxdt_Cipro_P = k12·Vc·C − k21·P` returned to the central compartment as `k21·P/Vp` | peripheral mass balance wrong by Vc/Vp |
| 6 | "fAUC/MIC" was the instantaneous free concentration ÷ MIC, with `EC50 = 2` | the documented > 125 AUC/MIC target never appeared anywhere; kill was saturated at all times |
| 7 | nitrofurantoin state was a urinary **amount** in mg compared with `EC50_nit = 64 µg/mL` | the prophylaxis arm's PD was meaningless |
| 8 | biofilm only grew (`kdisbio·Biofilm·Kill_drug` was its only sink) | the reservoir rose monotonically to 1 and stayed |
| 9 | recurrence had no mechanism (`krecurr` was a constant added to a log10 rate) | the model could not produce the recurrence reduction (S5, S6) that was its headline claim |
| 10 | the README's 7 scenario results, "7–10일 내 세균 청소", "재발률 60% 감소" | invented: the model could not run |
| 11 | references: 5 of 38 PMIDs matched their citation | the rest pointed at papers on childhood epilepsy, rat cognition, *C. elegans* fat storage, poliovirus vaccines … |
| 12 | map: inhibition and killing drawn with ordinary arrowheads | "Neutro → BacterialLoad" read as *increases* |

## 3. v2 model

Structure and parameter sources are in the header and `$PARAM` annotations of
`cpn_mrgsolve_model.R`. Design decisions worth stating:

- **Exact log transform.** Bacterial states are log10 CFU and their derivatives
  are `(µ − kill)/ln(10)`, the exact transform of the count equation. S13
  checks that the growth rate equals `MUK/ln(10)` log10/day.
- **Sterile is absorbing.** Growth and ascension are multiplied by a smooth
  presence factor that vanishes at the floor, so a cleared compartment stays
  cleared and lsoda does not chatter on a clamp. Only an inoculation event or
  ascension from a colonised bladder can restart an infection.
- **Two routes to chronicity.** Either the infection is never cleared
  (obstruction, diabetes, high-grade reflux, a resistant strain), or it is
  cleared but recurs — the colonisation hazard, reduced by prophylaxis and by
  acquired mucosal immunity, raised by reflux grade, residual urine,
  obstruction and diabetes.
- **Scarring is acute-injury driven.** The scar rate is a Hill function of the
  neutrophil burst plus a slow collagen term, which makes the delay to
  effective therapy the dominant modifiable determinant (C7: 2.5 % → 7.6 % of
  the cortex for a 4-day delay), as in Shaikh 2016.
- **Progression needs proteinuria.** Nephron loss continues only above
  0.3 g/day of protein; a kidney with a small scar is stable, one with 50 %
  cortical loss falls 4.8 mL/min/year and reaches ESKD in about 15 years,
  slowed 40 % by ACE inhibition (C18, C19).
- **Obstruction is not an antibiotic problem.** Drug delivery behind an
  obstruction is cut by 75 %, so an obstructed kidney is not sterilised by a
  14-day course (C20) — it needs drainage.

### Fitted parameters (3)

| Parameter | Value | Anchor |
|---|---|---|
| `H0` colonisation hazard | 1.78e-4 /d | RIVUR placebo recurrence 25.4 % at 2 y |
| `KSEL` resistance selection | 0.0214 /d | RIVUR: 63 % of breakthrough isolates TMP-SMX-resistant |
| `KSA` acute scar formation | 0.0209 /d | Shaikh 2010: scarring in 15 % after a first febrile UTI |

`EPPX` (maximum prophylactic efficacy) is **not** fitted. With both `EPPX` and
`KSEL` free the pair is only weakly identified — any loss of protection can be
read either as a lower efficacy or as faster selection — so `EPPX` is fixed at
0.95 (an inhibitory urinary concentration nearly abolishes the hazard while it
lasts) and the RIVUR prophylaxis arm is left as a prediction (15.3 % vs 12.8 %).

## 4. Results

### Checks (`cpn_validation_results.csv`, 60/64)

| Area | Pass | Note |
|---|---|---|
| Structural (S1-S15) | 15/15 | exact fixed point, absorbing sterile states, monotone scar, honoured `init()`, time-unit consistency, reversion of resistance |
| Pharmacokinetics (P1-P11) | 11/11 | cipro Cmax,ss 2.1 mg/L, AUC24 23.3 mg·h/L, t½ 3.9 h, urine 278 mg/L; TMP 2.05 mg/L, t½ 10.6 h, urine 131 mg/L; nitrofurantoin urine 90 mg/L; F applied exactly once |
| Clinical behaviour (C1-C20) | 20/20 | CRP peak 172 mg/L untreated, afebrile in 2 days on ciprofloxacin, eradication on day 3, delay → more scar, 7 d = 14 d, reflux → recurrence, prophylaxis and reimplantation → fewer, ACEi → lower MAP and slower slope, obstruction → failure |
| Trial anchors (T1-T18) | 14/18 | 3 fitted, 11 of 15 held-out within 1.5× |

### Trial replication (`cpn_vp_results.csv`, 200 virtual patients)

| Anchor | Observed | Model | Ratio | |
|---|---|---|---|---|
| RIVUR recurrence, placebo | 25.4 % | 27.3 % | 1.07 | fitted |
| RIVUR resistant breakthrough isolate, prophylaxis | 63 % | 59.7 % | 0.95 | fitted |
| Shaikh 2010 scarring after a first febrile UTI | 15 % | 17.5 % | 1.17 | fitted |
| RIVUR recurrence, TMP-SMX | 12.8 % | 15.3 % | 1.20 | held out |
| RIVUR new scarring, placebo | 11.9 % | 9.7 % | 0.82 | held out |
| RIVUR resistant isolate, placebo | 19 % | 18.5 % | 0.97 | held out |
| PRIVENT placebo, 12 months | 19 % | 14.5 % | 0.76 | held out |
| Swedish reflux trial, prophylaxis | 8 % | 7.1 % | 0.89 | held out |
| Talan 2000 cipro 7 d bacteriological cure | 99 % | 100 % | 1.01 | held out |
| Talan 2000 TMP-SMX 14 d | 89 % | 87.5 % | 0.98 | held out |
| Talan 2000 TMP-SMX, resistant strain | 50 % | 37 % | 0.74 | held out |
| Sandberg 2012, 7 d / 14 d | 97 / 96 % | 100 / 100 % | 1.03 / 1.04 | held out |
| Afebrile within 72 h | 90 % | 100 % | 1.11 | held out |

### The four misses (recorded, not patched away)

1. **Cochrane rate ratio for prophylaxis in women (0.21 observed, 0.7 modelled).**
   The hazard is reduced only while the urinary concentration is inhibitory.
   Nitrofurantoin leaves the bladder with the urine (t½ ≈ 2.8 h at 1.5 L/day),
   so a nightly dose protects for part of the day only. The real effect is
   larger, probably because prophylaxis also suppresses the faecal and
   periurethral reservoir between doses, which this model does not represent.
2. **PRIVENT prophylaxis arm (13 % observed, 6.6 % modelled).** The same
   mechanism in the other direction: over 12 months, before much resistance has
   been selected, the model protects more than the trial did. Adherence and
   resistance already present at entry are not modelled.
3. **RIVUR new scarring under prophylaxis (8.2 % observed, 5.0 % modelled)**, and
4. **Swedish reflux trial surveillance arm (19 % observed, 12.6 % modelled).**
   New scars are produced here only through a modelled recurrent episode, so the
   scarring endpoint inherits the recurrence endpoint's error and the model has
   no route to a scar without a symptomatic recurrence; in both trials some new
   defects appeared without one.

Also recorded as limitations: a single `RES` state carries resistance to one
drug at a time, so a run is set up either for trimethoprim or for
ciprofloxacin resistance (the virtual population draws both and picks the
relevant one); the hazard layer gives a probability of recurrence rather than
sampled episodes, which `cpn_vp.R` adds on top; and bacterial growth with
inter-strain virulence differences is lumped into `MUK`/`MUB`.

## 5. Map and references

- `cpn_qsp_model.dot`: 10 context clusters kept; 14 inhibition/killing edges
  redrawn with `arrowhead=tee` (they were ordinary arrows, so "neutrophils →
  bacterial burden" read as *increases*); a new cluster ⑪ lists the 28 ODE
  states and says explicitly that the rest of the map is mechanistic context
  rather than implemented state. Re-rendered to SVG and 150 dpi PNG.
- `cpn_references.md`: rewritten. v1 had 5/38 verified PMIDs; v2 has **65/65**,
  each checked against PubMed E-utilities, grouped into seven sections, and
  annotated with the part of the model it supports.
