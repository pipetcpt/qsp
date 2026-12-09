# Achalasia QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-09 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.x + mrgsolve 2.0.1 (compiled and executed), shiny `testServer` + headless Chromium (Playwright), Graphviz, PubMed E-utilities |
| Model version | v1 (original, 2026-06-30) → **v2** (this validation) |
| Verdict | **v1 failed** (procedures had no effect, mixed time units, non-steady baseline, 47/82 references wrong or unverifiable). **v2 passes** the checks below, with the stated misses in §4. |

## 1. Defects found in v1

### Code / ODEs
1. **Procedures did nothing.** `apply_procedure()` set `init(LES_PRESS = …)`, but `$MAIN` overwrote it with `LES_PRESS_0 = LES_REST`; PD, LHM and POEM trajectories were identical to no treatment (LESP 40.75 mmHg throughout).
2. **Mixed time units.** Doses used hours (`ii = 8`, `ii = 24*180`) while disease rates were labelled per day (`dil_rate` cm/day, `STASIS_PROD` mL/day, `BOT_KE` 1/day) and the runner's `end_days = 720` was in hours. Untreated oesophageal diameter grew from 3.6 to 12.7 cm in 30 days; retained volume reached 4 L.
3. **Baseline not a steady state.** Initial Eckardt 5.5 jumped to 9.0 within 24 h in every arm.
4. **Concentration units.** `Cp_ISDN` was ng/mL but `ISDN_EC50` was stated in mg/L; ISMN used a hard-coded 200 L volume; SL ISDN bioavailability was 1.0.
5. **Drug PD double-counted the cGMP pathway** (nitrate and PDE5 inhibitor combined as independent Bliss terms).
6. **QoL depended on AE states** that never reached 0 at baseline; `CYP3A4` multiplied clearance of tadalafil and sildenafil only in `$MAIN` locals.
7. **Shiny app** required `DT`, mixed months and hours (`horizon * 30` passed as hours), and its "procedure outcomes" tab read numbers from a static table, not the model.

### Mechanistic map
8. `NEURON_LOSS → nNOS` and `→ VIP` drawn as activation; `GABA → neuron loss` (inhibition) unsupported; the tee on `nifedipine → CCB block → Ca²⁺` also applied to the PK edge; measurements (IRP, EndoFLIP, TBE) were drawn as causes of the physiology; stasis drawn as a consequence of dilatation only. PK/PD labels (SL F = 1, ka 1.4/h, LESP falls of 25–30 %) contradicted the trial data.

### References
9. **45 of 80 PMIDs pointed to unrelated papers** (e.g. engraftment colitis, pine clines, zebrafish manganese). Two citations had no PMID, one was an "in press 2024 update" that does not exist, and several titles were altered (Sifrim 1994, Konturek, Wen 2010 "systematic review" is a Cochrane review from 2004, Schlottmann 2018 meta-analysis not found).

## 2. Changes made (v2)

- **ODE model rewritten**: 24 compartments, hours throughout, all fast states initialised at their quasi-steady values per subtype. Core chain INH → tone/relaxation → IRP → EGJ conductance `1/(1+(IRP/15)^5)` → retention → Eckardt items (dysphagia, regurgitation, chest pain from obstruction, distal spasm and acid exposure, weight item).
- **Procedures as doses** into disruption compartments (DIL heals with an individual half-life; MYO near-permanent; SPCUT = myotomy length over the spastic body, longer for POEM; FUNDO = Dor).
- **Drug PK re-parameterised** from PK literature (sildenafil CL 41 L/h, V 105 L, F 0.41; tadalafil CL/F 2.48 L/h, V/F 62.6 L; nifedipine CL 30 L/h, V 75 L; ISDN SL F 0.45, t½ 0.7 h). Nitrate and PDE5 inhibitors share one cGMP Emax (Loewe additivity).
- **Virtual population** (`ach_vpop`, log-normal IIV) and **trial replay** (`ach_trial`) with the EAT re-dilation protocol (up to two re-dilation series when Eckardt > 3 at 3-monthly checks).
- **Shiny app rewritten**: sources the model file, 8 tabs, depends only on shiny/mrgsolve/dplyr/ggplot2/tidyr, trial-validation tab runs the virtual population live.
- **Map**: edge semantics fixed (8 edges), labels updated to calibrated values, new cluster ⑮ linking every ODE state to the biology it represents; 158 nodes + legend, 16 clusters; SVG and 150-dpi PNG re-rendered.
- **References** regenerated from PubMed records: 87 entries, **87/87 verified** with `scripts/validate_refs.py`; notes state which parameter or target each paper supports.

## 3. Verification results (v2, from `Rscript ach_mrgsolve_model.R`)

**Steady state.** With progression frozen, max relative drift over 2 y: TONE, RET, BW, AET, DREV 0; SYM 1e-7. Untreated type II: LESP 40.0, IRP 28.0 mmHg, Eckardt 7.6, TBE5 7.2 cm, diameter 2.9 cm.

**Single-dose pharmacology (type II).**

| Drug | Model max LESP fall | Observed |
|---|---|---|
| ISDN 5 mg SL | 60.8 % at 29 min | 63.5 % at 10 min (Gelfond 1982) |
| Nifedipine 20 mg SL | 43.3 % at 67 min | 46.7 % at 30 min (Gelfond 1982) |
| Sildenafil 50 mg | 46.5 % at 55 min | ~50 % at 15–20 min, < 1 h (Bortolotti 2000) |
| BoNT 80 U, 1 week | −50 % | −33 % (Pasricha 1995) |

**Virtual-population trial replays (n = 400, success = Eckardt ≤ 3).**

| Endpoint | Model | Observed | |
|---|---|---|---|
| PD + re-dilation, 2 y | 86.8 % | 86 % (EAT) | ✓ |
| PD + re-dilation, 5 y | 78.2 % | 82 % (Moonen) | ✓ |
| LHM + Dor, 2 y | 93.5 % | 90 % (EAT), 81.7 % (Werner) | ✓ (high end) |
| LHM + Dor, 5 y | 83.0 % | 84 % (Moonen) | ✓ |
| POEM, 2 y | 93.0 % | 92 % (Ponds), 83 % (Werner) | ✓ (high end) |
| PD single series, 2 y | 73.2 % | 54 % (Ponds) | ✗ see §4 |
| PD patients re-dilated by 5 y | 42 % | 25 % (Moonen) | ✗ too many |
| BoNT 100 U, 1 y | 26.8 % | 32 % (Vaezi) | ✓ |
| BoNT single, 2 y | 9.8 % | 34 % (Zaninotto, two injections) | ~ different regimen |
| Subtype at 2 y, LHM: I / II / III | 80 / 97 / 100 % | 81 / 96 / 86 % (Rohof) | ✓ / ✓ / high |
| Subtype at 2 y, PD: type III | 68 % | 40 % (Rohof, n = 10) | ✗ high |
| LESP at 2 y, PD / LHM | 13.8 / 12.3 mmHg | 12 / 10 (EAT) | ✓ |
| IRP at 2 y, PD / POEM | 10.4 / 9.5 mmHg | 12.6 / 9.9 (Ponds) | ✓ |
| Abnormal acid exposure, PD / LHM / POEM | 11 / 18 / 41 % | 15 / 23 % (EAT); 17 / 39 % (Repici) | ✓ |

**Shiny.** 13 outputs evaluated without error in `shiny::testServer` with three input sets (subtypes I–III, all four drugs, single and multiple dosing); the app was launched with `runApp` and all 8 tabs, including a live trial replay, rendered in headless Chromium with no page or Shiny errors.

## 4. Known limitations (stated, not hidden)

- **PD single-series durability.** Ponds 2019 (54 % at 2 y) and EAT (86 % with only ~25 % re-dilated by 5 y) are hard to reconcile; the model sits between them (73 %) and re-dilates too many patients (42 %).
- **Botulinum toxin symptom response.** The LES pressure fall is reproduced (somewhat overshot at the median cholinergic share 0.55), but the early symptomatic response (~80 % at 1 month, Annese 2000) is under-predicted (~60 %). Vaezi 1999 observed symptom relief without objective change, which a purely mechanical model cannot produce.
- **Drug timing.** Meal intake is time-averaged, and the peak effects of ISDN and sildenafil occur later than observed (PK-driven, no effect compartment). The model gives partial symptom relief with nitrates and nifedipine (Eckardt 7.7 → ~4.5 at 4 weeks), whereas the only placebo-controlled crossover (Triadafilopoulos 1991) found no symptomatic benefit; read drug scenarios as optimistic.
- **Tadalafil** has no achalasia data; its EC50 was scaled from sildenafil by unbound PDE5 IC50 and its sustained effect (Eckardt 1.5) is an untested prediction.
- **Type III with PD** is more successful than in Rohof (68 % vs 40 %, small n). Spasm is represented by a single SPCUT state.
- Neuron-loss kinetics (KLOSS, TINFL), the fixed-dilatation rate and the reflux-drive parameters are assumptions, chosen to be consistent with slow natural history and the trial reflux rates; they are not measured.
