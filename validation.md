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

**Next in queue · 다음 순서:** `achalasia/`
