# Model Validation Log · 모델 검증 기록

From 2026-12-09 the library stops adding new diseases. Instead, the scheduled routine re-validates the existing models **one at a time, in alphabetical order of directory name**, using the latest Claude model.

2026-12-09부터 신규 질환 추가를 중단하고, 정기 루틴이 기존 모델을 **디렉토리 이름의 알파벳 순서대로 하나씩** 최신 Claude 모델로 재검증합니다.

## What each validation checks · 검증 항목

| Area | Check |
|------|-------|
| References | Every PMID is fetched from PubMed E-utilities and its title compared with the citation (`python3 scripts/validate_refs.py <file>`). Wrong PMIDs are corrected, fabricated or off-topic entries are replaced, and calibration sources are added. |
| ODEs | Units are consistent, the untreated baseline is a genuine steady state, mass balance holds, and parameters are traceable to a source or flagged as assumptions. |
| Code | The mrgsolve model compiles and runs end to end in R. |
| Calibration | Model outputs are compared with the key clinical trials and natural-history data; any target the model misses is recorded. |
| Shiny | Every output renders in `shiny::testServer`, and the app is launched and viewed in headless Chromium. |
| Map | The DOT file is checked for direction, inhibition semantics and consistency with the ODE model, then re-rendered to SVG and 150 dpi PNG when it changes. |

## Validation records · 검증 기록

| # | Date (UTC) | Model (directory) | Validated by | Verdict before → after | Main findings | Report |
|---|-----------|-------------------|--------------|------------------------|---------------|--------|
| 1 | 2026-12-09 | Abdominal Aortic Aneurysm (`abdominal-aortic-aneurysm/`) | Claude Code · `claude-opus-5-5` (Claude Opus 5.5) | FAIL → PASS (v2) | v1 did not compile; PK in hours and PD in days in one ODE system (diameter grew 44 mm/y); baseline not a steady state; 29/48 PMIDs wrong and 2 fabricated references; the model claimed a doxycycline benefit that the PHAST and N-TA3CT RCTs refute. v2 has 21 ODEs, is calibrated to RESCAN growth and rupture, reproduces the null doxycycline, propranolol, telmisartan and statin results, has 55/55 references verified, an 8-tab Shiny app that sources the model, and a directed map with 149 nodes in 14 clusters. | [aaa_validation_report.md](abdominal-aortic-aneurysm/aaa_validation_report.md) |
| 2 | 2026-12-09 | Achalasia (`achalasia/`) | Claude Code · `claude-opus-5-5` (Claude Opus 5.5) | FAIL → PASS (v2) | v1 compiled but PD/LHM/POEM had no effect (initial condition overwritten in $MAIN); hourly doses mixed with per-day disease rates (diameter 3.6 → 12.7 cm and 4 L retention in 30 days); baseline not steady; 45/80 PMIDs wrong and 2 missing. v2 has 24 ODEs in hours and a virtual population that reproduces EAT (PD 86.8 % vs 86 %, LHM 5 y 83 % vs 84 %), Ponds/Werner POEM (93 %), Vaezi BoNT 1 y (27 % vs 32 %) and post-myotomy reflux (POEM 41 % vs 39 %); misses Ponds PD single series (73 % vs 54 %) and BoNT early symptom response. 87/87 references verified, 8-tab Shiny app sources the model, map edges corrected and re-rendered with a 16th cluster for the ODE states. | [ach_validation_report.md](achalasia/ach_validation_report.md) |
| 3 | 2026-12-09 | Achondroplasia (`achondroplasia/`) | Claude Code · `claude-opus-5-5` (Claude Opus 5.5) | FAIL → PASS (v2) | v1 did not compile (compartments in $CAPTURE, states assigned in $MAIN); hours and years mixed in structural rates; constant 3.9 cm/y growth at every age; drug effects never simulated; 3 of 10 scenarios were stubs; map had unreadable dark nodes and 9 inhibition/direction errors. References were already correct (50/50). v2 has 21 ODEs in hours with an age-dependent ACH growth curve (adult 127.5 cm) and reproduces vosoritide PK (Cmax 4.7 ng/mL, Tmax 15 min) and its 2.5–30 µg/kg plateau, the phase 3 (+1.63 vs +1.57 cm/y, Δz +0.27 vs +0.28), infant (+0.92) and ApproaCH (+1.49) results, and PROPEL 3 at the low end (+1.61 vs +1.74). Misses: GH adult-height gain (+6.5 vs +3.5 cm), 3-y vosoritide gain 15 % low, adult-height projections untested. 62/62 references verified; 8-tab Shiny app sources the model; map re-rendered with 16 clusters. | [acdp_validation_report.md](achondroplasia/acdp_validation_report.md) |
| 4 | 2026-12-09 | Acne Vulgaris (`acne-vulgaris/`) | Claude Code · `claude-opus-5-5` (Claude Opus 5.5) | PARTIAL → PASS (v2) | v1 compiled and its 55-ODE baseline was a true steady state, but its calibration table was self-declared: vehicle 27 % vs 35–39 %, scenarios did not match their trials (sarecycline and doxycycline 40 mg run with adapalene), IGA success uncalibrated (A0.3/BPO 14 % vs 33.7 %), canrenone ~4.5× too high, and the isotretinoin 120–150 mg/kg rule called "emergent" although it is encoded. The Shiny app crashed on single-drug regimens, dosed every patient at 62 kg and let sliders override the phenotype. v2 reproduces vehicle, A0.3/BPO (68 % / 33 %), clascoterone IL, sarecycline IL, doxycycline 40 ≈ 100 mg, isotretinoin PK/food effect/sebum/TG and canrenone PK; misses severe combination therapy (IL 78 vs 66 %, IGA success 27 vs 37 %) and under-predicts IGA success for clascoterone/sarecycline. 117/117 references verified (7 calibration sources added), 12-tab Shiny app tested, 3 map edges fixed and re-rendered. | [acn_validation_report.md](acne-vulgaris/acn_validation_report.md) |

**Next in queue · 다음 순서:** `acromegaly/`
