# Bile acid diarrhoea / malabsorption QSP model — validation report

| Item | Detail |
|------|--------|
| Validation date | 2026-12-13 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), shiny 1.8 `testServer` + headless Chromium (Playwright), numpy 2.5 / scipy 1.18, Graphviz 2.43, PubMed E-utilities |
| Model version | v1.0 (51 ODE states, never compiled in R) → **v1.1** (52 ODE states; two defects fixed, equations otherwise unchanged) |
| Verdict | **FAIL → PASS (v1.1), 55/55 checks.** This is the first model in the library whose *physiology* survived validation intact: the healthy state is an exact steady state, bile acid mass balance closes to 1.2e-7, and all 20 normal-physiology and lesion-axis targets were already met. Two defects were found and fixed. (1) **The mrgsolve model had never compiled.** Six C++ declarations were written as comma lists under `$PLUGIN autodec` (`double J12 = ..., J23 = ...;`), which autodec does not declare, so `mcode_cache()` failed on the first call and no number in the directory had ever come out of R — they all came from the independent Python re-implementation, which did run. (2) **Obeticholic acid had no enterohepatic cycle**, so the drug left the ileum between doses and the model reported *fasting FGF19 falling* 84 → 65 pg/mL on OCA 25 mg — the exact opposite of the trial the README cites as its source (Walters 2015, PMID 25329562: 133 → 237 pg/mL, +78 %). With hepatic uptake, conjugation and biliary return added, the model gives +78.6 % in the same patient type. Two model claims changed as a result and are recorded below. References: **134/134 PMIDs verified** (no change needed — the best reference file validated so far). Shiny: 113/113 renders under 4 input sets, all 10 tabs opened in Chromium with no output errors. |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `Rscript bam_mrgsolve_model.R` | **Failed to build.** `$PLUGIN autodec` declares only names on the left of a single `=`; six variables declared in comma lists (`J23`, `J3c`, `fb2`, `fb3`, `fc2`, `fc4`) were therefore undeclared at compile time. Fixed by splitting them into separate `double` declarations. After the fix the model compiles in ~2 s and all 14 scenarios run in ~2 s. |
| ODEs | 200-day healthy run; day-150 vs day-200 day-averages | Genuine steady state: maximum relative drift **7.8e-8**. No negative state in any of 10 runs (minimum state −1.1e-21). |
| Mass balance | synthesis vs faecal loss at steady state | Closes to **1.2e-7** relative. This matters structurally: the model's central claim (colonic load ≡ hepatic synthesis, so malabsorption alone cannot raise the load) is only true if mass balance holds. |
| Units | Line-by-line | Consistent. Time in hours throughout, bile acid in µmol, water in mL, concentrations formed as µmol/mL × 1000 → µM or µmol/mL → mM with the matching compartment volume. The SeHCAT tracer is a pure fractional-turnover readout and was verified to equal exp(−7·k) exactly. |
| R vs Python | 14 scenarios, both implementations | Agree to 3 significant figures (e.g. untreated reference patient: stool 550.3 mL/day in R vs 550 in Python; C4 59.50 vs 59.5; faecal BA 2049 vs 2048). The Python file is a faithful mirror, and the same two fixes were applied to it. |
| Calibration | 55 checks in `bam_validation.R` → `bam_calibration.csv` | **55/55 pass** (5 structural, 5 calibrated, 40 held out, 5 falsifiers). |
| Pharmacology | Trial abstracts fetched from PubMed and compared | OCA defect found (below). Colesevelam, tropifexor, elobixibat, loperamide and rifaximin behave in the direction and the biomarker pattern the trials report. |
| Shiny | 29 outputs forced under 4 input sets in `testServer` (moderate type 1; type 2 on colesevelam + OCA + loperamide + rifaximin after cholecystectomy; healthy gut on elobixibat; an extreme double lesion on four drugs for 120 days), then the app launched on port 7788 and all 10 tabs opened in headless Chromium | **113/113 renders, 0 output errors.** Only console message is a favicon 404. One environment trap recorded: the app's Korean UI strings make `sourceUTF8()` fail under the C locale, so it must be started with `LANG=C.UTF-8`. |
| Map | Checked against the ODE file, then re-rendered | 138 nodes, 12 clusters, 158 edges. Direction and inhibition semantics are consistent with the equations. One node and two edges added for the OCA enterohepatic cycle; SVG and 150 dpi PNG regenerated. |
| References | Every PMID fetched from E-utilities (`scripts/validate_refs.py`) | **134/134 correct**, including PMID 6360 (a genuine four-digit 1976 record, not a typo). No entry needed replacing. |

---

## 2. Defects found

### D1 — the mrgsolve model had never compiled (severity: high)

```
711:16: error: 'J23' was not declared in this scope
  double J12 = kt*ILE1, J23 = kt*ILE2, J3c = kile*TRANS*ILE3;
```

Six variables, in three comma-separated declarations in `$ODE`. Under `$PLUGIN autodec`
mrgsolve scans for `name = ` at the start of a statement and declares those names; the
second and third names of a comma list are never seen. The build therefore failed on
`mcode_cache()`, i.e. on the first line of the file that does any work.

Consequence: every number in `README.md` and in the console block came from
`bam_verify_python.py`, the independent re-implementation, which does run. That is why
the error survived — the Python mirror was healthy, so the directory looked verified.
It also means the R file, the Shiny app that sources it, and the "reproduce it yourself"
instructions in the README had never worked for any reader.

Fixed by splitting the three declarations into six.

### D2 — obeticholic acid had no enterohepatic cycle (severity: high)

v1 gave OCA a one-way PK: gut lumen → enterocyte → plasma → eliminated
(`kOCAout` 0.055/h, t½ 12.6 h). Obeticholic acid is 6α-ethyl-CDCA: the liver takes it
up, conjugates it and secretes it in bile, and it recycles with the endogenous pool with
an effective half-life of days. Without that cycle the drug was gone from the ileum long
before the next morning, so at the fasting sampling time the only FXR ligand left was
endogenous bile acid — and that pool had shrunk, because the drug had worked. The model therefore reported **fasting FGF19 falling** on OCA (84 → 65 pg/mL in the type-1 reference patient, and −2.8 % in the type-2 trial population):

| | v1 | v1.1 | Walters 2015 (PMID 25329562) |
|---|---:|---:|---:|
| fasting FGF19, type 2 patient (pg/mL) | 110.6 → 107.6 (**−2.8 %**) | 110.6 → 197.6 (**+78.6 %**) | 133 → 237 (**+78 %**) |
| fasting C4 | −6.7 % | **−29.6 %** | significant fall |
| stool frequency | −8.4 % | **−35.4 %** | −24 % |
| LDL-C | +2.5 % | **+12.9 %** | total and LDL cholesterol rose |

Fixed by adding one compartment, `OCAh` (hepatic + biliary OCA), and routing plasma OCA
through it back into the gut lumen on the meal-driven bile flow:

```
Jbil_oca  = kOCAbil*(0.35 + 1.3*M)*OCAh
dxdt_OCAg = Jbil_oca - (kaO + kOCAgo)*OCAg
dxdt_OCAp = kOCAep*OCAe - (kOCAhep + kOCAout)*OCAp
dxdt_OCAh = kOCAhep*OCAp - Jbil_oca
```

with `kOCAhep` 1.5/h (high hepatic extraction, NTCP/OATP), `kOCAbil` 0.12/h and
`kOCAout` lowered from 0.055 to 0.010/h, since faecal loss of the recycling drug now
carries the elimination that `kOCAout` used to lump. **The luminal loss constant
`kOCAgo` was left at its v1 value of 0.15/h**: the +78.6 % FGF19 result is what the
structure gives at the unchanged parameter, not a refit.

---

## 3. Two model claims changed

Both are consequences of D2 and are now corrected in `README.md`.

1. **"The sequestrant + FXR agonist combination is superadditive."** v1: observed
   −58.3 % stool water vs −53.1 % expected under Bliss independence. v1.1: −84.5 %
   observed vs −87.5 % expected — Bliss-independent, if anything slightly less than
   additive, because OCA alone now takes the reference patient close to the floor.
   The *mechanistic* reason the claim was made (the agonist supplies the signal the
   sequestrant removes) is still in the model; it is simply no longer worth extra
   percentage points once the agonist is dosed properly.
2. **OCA's effect size.** v1 understated it (−33 % stool water in the type-1 reference
   patient); v1.1 overstates it (−82 %) relative to the trial's −24 % stool frequency.
   This is not an OCA-specific problem — tropifexor (−81.7 %) and elobixibat overshoot
   the same way — but a global overestimate of loop gain for any intervention that
   lowers hepatic synthesis `S`. It is now stated as such in README §11.

---

## 4. What was *not* wrong

Worth recording, because it is unusual in this library:

- The healthy baseline is a true fixed point and all 17 normal-physiology targets
  (pool size, cycles/day, duodenal delivery, per-pass conservation 0.976, synthesis
  0.30 g/day, faecal loss 0.30 g/day, pool composition, C4 17.5, FGF19 247,
  SeHCAT 50.4 %, peak duodenal 7.9 mM, secretory drive 1.16 mM-eq, stool 128 mL/day,
  1.09 BM/day, faecal fat 3.6 g, LDL-C 126, oxalate 33 mg/day) sit inside their
  reference ranges with only 7 fitted parameters.
- The central experiment survives: with the FGF19 → CYP7A1 loop frozen, φ 1.00 → 0.05
  moves the colonic bile acid load by 0.011 % and stool water by 0.26 %, while SeHCAT
  still collapses to 0.004 %. With the loop live the same lesion multiplies the load
  5.56×.
- The model's own negative result also survives: the transit–absorption positive
  feedback has a measured loop gain below 1 at every parameter setting tested, and a
  120-day run after a transient insult returns to baseline within 3.5e-5. The model
  refuses to produce a self-latching state, which is the honest answer and was not
  put in by hand.
- All 134 references are correct. No PMID in this directory pointed at the wrong paper.

## 5. Residual limitations (unchanged or newly recorded)

1. The 100 cm rule lands at 34–40 cm (known, documented in README §6 and §11).
2. Drug effect sizes overshoot across the board — see §3.2 above.
3. Mekjian 1971 (PMID 4938344) found deoxycholate secretory at 3 mM and
   chenodeoxycholate only at 5 mM, i.e. a potency ratio near 0.6; the model uses
   `wCDCA/wDCA` = 0.87. Minor, inside the semi-quantitative tolerance of the model,
   recorded here rather than changed.
4. The Shiny app needs a UTF-8 locale to start (now in README §11 and §12).

---

*Files changed in this validation: `bam_mrgsolve_model.R`, `bam_verify_python.py`,
`bam_verification_output.txt` (regenerated), `bam_qsp_model.dot` / `.svg` / `.png`
(re-rendered), `README.md`, and new `bam_validation.R`, `bam_calibration.csv`,
`bam_validation_output.txt`, `bam_validation_report.md`.*
