# Bartter & Gitelman Syndrome QSP model — validation report (partial)

| Item | Detail |
|------|--------|
| Validation date | 2026-12-12 (UTC) |
| Validated by | Claude Code (Anthropic), model `claude-opus-5-5` (Claude Opus 5.5), scheduled validation routine |
| Toolchain | R 4.3.3 + mrgsolve 2.0.1 (compiled and run), PubMed E-utilities |
| Model version | v1.0 (38 ODEs), unchanged in this run |
| Verdict | **FAIL, still open.** The references are fixed (71/71). The model rebuild was started but did not finish in this run, so the v1 model, Shiny app and map are still in the repository unchanged. The next run must rebuild them before the next directory is validated. |

---

## 1. What was checked

| Area | Method | Result |
|------|--------|--------|
| Code | `source("bgs_mrgsolve_model.R")` | It compiles and runs. |
| ODEs | The healthy reference was run for 600 days with no lesion and no drug. | **The starting state is not a steady state.** Over 600 days ECF volume grew from 12 to 519 L, serum K rose from 4.2 to 60 mmol/L, bicarbonate went from 25 to −1.9 mmol/L and chloride from 103 to 65 mmol/L. At t = 0, sodium excretion was 27 mmol/day against an intake of 150 mmol/day. Nothing (such as pressure natriuresis) brought sodium back into balance, and ECF chloride and bicarbonate were separate free states with no electroneutrality constraint. |
| Phenotypes | `bgs_vpop()` (600-day burn-in for each genotype). | Every genotype diverged. In Gitelman, Bartter III/IV and EAST, K hit its 0.5 mmol/L floor, HCO3 reached about 20,000 mmol/L, Cl about −10⁷ mmol/L and urine volume its 25 L/day cap. The "emergent" phenotype table in the file header is not something the code produces. |
| Pharmacology vs trials | Read against the abstracts of the cited trials. | (1) v1 says COX inhibition is "nearly inert" in Gitelman. In the only RCT (Blanchard 2015, PMID 25012174; n = 30, crossover), indomethacin 75 mg was the **most** effective drug: K +0.38 mmol/L (95% CI 0.23–0.53), vs eplerenone +0.15 and amiloride +0.19, and it lowered eGFR and renin. (2) v1 gives Bartter III a large TAL lesion (FTAL 0.45). Nozu 2010 (PMID 20810575) found that CLCNKB patients respond normally to furosemide and not to thiazide, so the lesion sits mainly in the DCT. (3) Drug PK is not scaled to body weight: indomethacin V and the celecoxib and amiloride CL are adult values even in the 12 kg child scenarios. (4) The trial drug eplerenone is missing. |
| References | Every PMID checked with `scripts/validate_refs.py`, plus author, year and journal against esummary. | v1: 35/71 correct. Most of the wrong PMIDs were off by 1–3 digits. #55 cited a title that does not exist ("Nephrocalcinosis in salt-losing tubulopathies"); #66, #68 and #69 mixed up authors and PMIDs; #59 named the wrong journal; #62 (Kim 2016 pseudo-Bartter) could not be found in PubMed. **Fixed: 71/71 verified.** #62 was replaced by Walsh 2018 (Clin Kidney J, PMID 29942493), a genotype–phenotype calibration source. |

## 2. Calibration targets collected for the rebuild (from verified abstracts)

| Target | Source |
|---|---|
| Gitelman on constant K/Mg: K 2.8 ± 0.4; ΔK indomethacin 75 mg +0.38 (0.23–0.53), eplerenone 150 mg +0.15 (0.02–0.29), amiloride 20 mg +0.19 (0.05–0.33); aldosterone ×3 on eplerenone/amiloride; indomethacin lowers eGFR and renin | Blanchard 2015 |
| BS on long-term indomethacin: creatinine clearance 67.4 on drug vs 96.5 mL/min/1.73 m² after withdrawal | Reinalter 2001 (PMID 11562620) |
| aBS/HPS: indomethacin or a COX-2 inhibitor brings urinary PGE2 back to normal and suppresses hyperreninaemia | Reinalter 2002 (PMID 12081585) |
| HCT test: ΔFECl < 2.3 % in GS; normal or increased response in BS | Colussi 2007 (PMID 17699451) |
| Furosemide/thiazide tests: SLC12A1 no furosemide response; SLC12A3 and CLCNKB no thiazide response; CLCNKB normal furosemide response; KCNJ1 responds to both | Nozu 2010 |
| CLCNKB has the lowest K and Mg and the highest HCO3; most SLC12A1/KCNJ1 patients have nephrocalcinosis (1/17 CLCNKB, 0 GS); height SDS −1.2; impaired eGFR mainly in SLC12A1 | Walsh 2018 |
| BS3: CKD in 25 % after a median of 8 years | Seys 2017 (PMID 28381550) |
| Urinary Ca/Cr > 0.20 in BS; ≤ 0.20 with Mg < 0.75 mmol/L in GS | Bettinelli 1992 |
| GS off treatment: QTc prolonged in 11/27 | Bettinelli 2002 (PMID 12110021) |

## 3. Status

- `bgs_references.md`: corrected (71/71).
- `bgs_mrgsolve_model.R`, `bgs_shiny_app.R`, `bgs_qsp_model.*`: **v1, not yet rebuilt.** The Shiny app sources the non-steady-state v1 model, so its outputs are not valid.
- Next run: rebuild the model so the healthy state is an exact steady state (derived reference constants, pressure natriuresis, chloride from electroneutrality), recalibrate it to the targets above, then rewrite the Shiny app and redraw the map.
